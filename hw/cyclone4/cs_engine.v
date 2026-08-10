// ============================================================================
// Collective-State engine, version A: the hardware-equivalence machine
// ============================================================================
// One sequential update engine implementing EXACTLY the integer clock cell of
// docs/CELL_SPEC.md and cpp/nspc_multicluster.cpp (clockRunInt, cbits = 4,
// q = 8): 3-bit state, signed small-J interaction through an 8-entry cosine
// table, integer Delta-E accumulator, midpoint acceptance ROM, xorshift64*
// randomness -- in the same call order as the C++ reference, so the two
// dynamics are bit-for-bit identical, trajectory by trajectory.
//
// MEMORY TIMING is the thing this version exists to get right. A Verilog reg
// array reads combinationally in simulation; on the FPGA the same array is a
// synchronous M9K block whose data arrives a cycle late. The first hardware
// build met timing with 19.7 ns of slack and still did nothing, because the
// FSM consumed memory data in the cycle it issued the address. The fix is
// explicit rather than hopeful:
//   * state_q and csr_row are forced into logic (192 and 1040 bits), so their
//     reads really are combinational in both worlds;
//   * csr_ent (7.7 kbit) and rom (86.5 kbit) stay in M9K and are read through
//     registers, with a wait state so data is used the cycle AFTER the address
//     is presented.
// The extra states cost throughput and buy the only thing that matters here:
// the hardware runs the same computation the simulation does.
//
// Board pin map and programming path: see BOARD_NOTES.md. The z_crit port is
// deliberately unused in version A -- the threshold is empirical (queue item
// Q-H), so it stays firmware-settable and the RTL will not change when a
// derived constant arrives.
// ============================================================================
`include "params.vh"

module cs_engine (
    input  wire        clk,
    input  wire        rst,
    input  wire [63:0] seed,
    input  wire [15:0] z_crit,             // version-B hook; unused in A
    input  wire [7:0]  probe_addr,         // read-only observation port
    output wire [2:0]  probe_state,
    output reg         done,
    output reg  [15:0] sweep_count
);
    // ------------------------------------------------------------- memories
    (* ramstyle = "logic" *) reg [15:0] csr_row [0:`N];
    reg [15:0] csr_ent [0:`ENTRIES-1];              // M9K, registered read
    reg [15:0] rom     [0:`ROMWORDS-1];             // M9K, registered read
    (* ramstyle = "logic" *) reg [2:0]  state_q [0:`N-1];

    initial begin
        $readmemh("csr_row.hex", csr_row);
        $readmemh("csr_ent.hex", csr_ent);
        $readmemh("rom.hex",     rom);
    end

    assign probe_state = state_q[probe_addr];

    // 8-entry cosine table at C = 7 (cbits = 4): round(7*cos(2*pi*j/8))
    function signed [7:0] ctab(input [2:0] j);
        case (j)
            3'd0: ctab =  8'sd7;
            3'd1: ctab =  8'sd5;
            3'd2: ctab =  8'sd0;
            3'd3: ctab = -8'sd5;
            3'd4: ctab = -8'sd7;
            3'd5: ctab = -8'sd5;
            3'd6: ctab =  8'sd0;
            3'd7: ctab =  8'sd5;
        endcase
    endfunction

    // ----------------------------------------------------------------- fsm
    localparam S_INIT   = 4'd0;
    localparam S_PROP   = 4'd1;
    localparam S_EDGE_A = 4'd2;   // present csr_ent address
    localparam S_EDGE_B = 4'd3;   // accumulate the registered entry
    localparam S_DECIDE = 4'd4;   // present rom address
    localparam S_ROM_W  = 4'd5;   // rom data lands in thr
    localparam S_ROM    = 4'd6;   // compare and accept
    localparam S_NEXT   = 4'd7;
    localparam S_HALT   = 4'd8;

    reg [3:0] fsm;

    // ----------------------------------------------------------------- rng
    // Combinational advance from the FSM state: the generator steps on the
    // same edge the consumer registers the draw, so back-to-back consumers
    // each get a fresh value. Exactly one advance per consumed draw -- S_INIT
    // once per node, S_PROP once per node, S_ROM once per stochastic decision
    // -- which is what keeps the stream aligned with the C++ call order.
    wire        rng_advance = !rst && (fsm == S_INIT || fsm == S_PROP || fsm == S_ROM);
    wire [63:0] rng_draw;
    cs_rng64 rng (.clk(clk), .rst(rst), .seed(seed), .step(rng_advance), .draw(rng_draw));

    reg [7:0]         node;
    reg [15:0]        entry, entry_end;
    reg [2:0]         cur, prop;
    reg signed [11:0] delta;
    reg [15:0]        thr;
    reg [4:0]         t_idx;
    reg [15:0]        ent_q;                        // registered csr_ent output

    wire        e_field  = ent_q[15];
    wire signed [6:0] eJ = ent_q[14:8];
    wire [7:0]  e_nbr    = ent_q[7:0];
    wire [2:0]  s_j      = e_field ? 3'd0 : state_q[e_nbr];
    wire [2:0]  ds_cur   = cur  - s_j;              // mod-8 wrap is free
    wire [2:0]  ds_prop  = prop - s_j;
    wire signed [11:0] contrib =
        $signed(eJ) * (ctab(ds_prop) - ctab(ds_cur));

    wire [11:0] delta_clamped = (delta > `DMAX) ? `DMAX : delta[11:0];
    wire [15:0] rom_addr = t_idx * (`DMAX + 16'd1) + {4'd0, delta_clamped};

    always @(posedge clk) begin
        // Registered memory reads: address this cycle, data the next.
        ent_q <= csr_ent[entry];
        thr   <= rom[rom_addr];

        if (rst) begin
            fsm <= S_INIT; node <= 8'd0; sweep_count <= 16'd0; done <= 1'b0;
        end else begin
            case (fsm)
                S_INIT: begin
                    // c[v] = top 3 bits of the draw: exactly rng.below(8)
                    state_q[node] <= rng_draw[63:61];
                    if (node == `N-1) begin
                        node <= 8'd0;
                        fsm  <= S_PROP;
                    end else node <= node + 8'd1;
                end
                S_PROP: begin
                    // stepdir: uniform() < 0.5 is exactly draw bit 63 == 0
                    cur       <= state_q[node];
                    prop      <= rng_draw[63] ? state_q[node] + 3'd7
                                              : state_q[node] + 3'd1;
                    delta     <= 12'sd0;
                    entry     <= csr_row[node];
                    entry_end <= csr_row[node+1];
                    t_idx     <= sweep_count[12:8];   // sweep*32/8192
                    fsm       <= (csr_row[node] == csr_row[node+1]) ? S_DECIDE
                                                                    : S_EDGE_A;
                end
                S_EDGE_A: fsm <= S_EDGE_B;            // ent_q fills this cycle
                S_EDGE_B: begin
                    delta <= delta + contrib;
                    entry <= entry + 16'd1;
                    fsm   <= (entry + 16'd1 == entry_end) ? S_DECIDE : S_EDGE_A;
                end
                S_DECIDE: begin
                    if (delta <= 0) begin
                        state_q[node] <= prop;        // accept, no draw
                        fsm <= S_NEXT;
                    end else fsm <= S_ROM_W;          // rom_addr already up
                end
                S_ROM_W: fsm <= S_ROM;                // thr fills this cycle
                S_ROM: begin
                    // accept iff the draw's top 16 bits < threshold (strict)
                    if (rng_draw[63:48] < thr) state_q[node] <= prop;
                    fsm <= S_NEXT;
                end
                S_NEXT: begin
                    if (node == `N-1) begin
                        node <= 8'd0;
                        if (sweep_count == `SWEEPS-1) begin
                            done <= 1'b1;
                            fsm  <= S_HALT;
                        end else begin
                            sweep_count <= sweep_count + 16'd1;
                            fsm <= S_PROP;
                        end
                    end else begin
                        node <= node + 8'd1;
                        fsm  <= S_PROP;
                    end
                end
                S_HALT: ;                             // hold
                default: fsm <= S_INIT;
            endcase
        end
    end
endmodule
