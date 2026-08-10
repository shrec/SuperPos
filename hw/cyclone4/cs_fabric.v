// ============================================================================
// Collective-State fabric, version B: the chromatic parallel engine
// ============================================================================
// P node engines updating one colour class at a time. Nodes of a class are
// mutually non-adjacent, so the simultaneous class update IS a sequential
// update in colour-major order (Proposition 6.9) -- the same Metropolis
// family, reordered. That is why a timing ratio against the chromatic C++
// reference is an acceleration and not a change of algorithm, and it is the
// only schedule for which VERSION_B_PROTOCOL.md permits a hardware number.
//
// Everything the schedule depends on is BAKED by nspc_parallel_fabric
// --vectors: the colouring, the lane assignment, the padded edge tables. The
// RTL derives none of it, so what silicon runs is provably the schedule the
// C++ measured. Stage 1 of the protocol is bit-for-bit equality with
// runScheduled(..., Chromatic, ...); a fabric that has not passed it has no
// stage 2.
//
// THREE STRUCTURAL DECISIONS, each forced by the EP4CE6 rather than chosen:
//
//  1. One shared pipelined multiplier. Per-lane xorshift64* would need P
//     64x64 multipliers; there are not enough embedded multipliers on this
//     part for two, let alone eight. Requests are tagged and issued one per
//     cycle, which is enough because a node update consumes at most two draws.
//
//  2. Both proposals accumulated. A lane cannot start its edge sum until it
//     knows its proposal, and the proposal comes from a draw four cycles deep
//     in the multiplier. So each lane accumulates Delta-E for BOTH the +1 and
//     the -1 proposal and selects at the end -- the edge phase and the RNG
//     phase then overlap completely, and the multiplier's latency is paid once
//     per class instead of once per node.
//
//  3. Padded per-class edge rows. All P lanes read slot i of class k from one
//     wide word in the same cycle. Padding is a zero entry, whose J = 0
//     contributes exactly nothing -- arithmetically invisible, not masked, so
//     no pad can ever perturb a sum.
//
// The per-node RNG streams are the reference's, not a convenience: lane p
// carries the stream of whichever node it holds in the current class, read and
// written through one simple-dual-port memory. Streams are seeded on chip by
// the splitmix64 sequencer, so a restart controller will need no host.
//
// Tags separate the three kinds of draw: 0..P-1 are lane draws, 14 is an
// initial-state draw, 15 is a raw splitmix multiply. Only lane tags are
// captured into lane registers, so a stray return can never land in one.
// ============================================================================
`include "fab_params.vh"

// The lane multiplies are 7 bits by 6 and there are 2P of them; on this part
// the embedded multipliers are a hard wall at 30 nine-bit elements and
// cs_mul64 needs 20 of them, so the lanes are told to use logic. Left to
// itself the fitter spends the last ten on lanes and then has none for
// anything version B still has to grow into.
(* multstyle = "logic" *)
module cs_fabric (
    input  wire        clk,
    input  wire        rst,             // synchronous
    input  wire [63:0] seed,            // run r uses seed + r
    input  wire        restart_en,      // 0: one schedule, then halt
    input  wire [7:0]  probe_addr,
    output wire [2:0]  probe_state,
    output reg         done,
    output reg  [15:0] sweep_count,
    output reg  [31:0] cycles,          // this run's cycles, seeding excluded
    // The on-chip harness (VERSION_B_PROTOCOL.md section 3). The TTS optimum
    // is 256-sweep trajectories, so a solver is a restart engine; a host that
    // mediated each run would put its own latency inside the measurement.
    output reg  [31:0] runs,
    output reg  [31:0] solves,
    output reg  [31:0] solve_vec,       // outcome of runs 0..31, bit r = run r
    output reg  [47:0] total_cycles     // everything, seeding included
);
    localparam [63:0] MULT   = 64'h2545F4914F6CDD1D;   // xorshift64* constant
    localparam [63:0] SM_C1  = 64'hBF58476D1CE4E5B9;   // splitmix64 constants
    localparam [63:0] SM_C2  = 64'h94D049BB133111EB;
    localparam [63:0] RNGDEF = 64'h9E3779B97F4A7C15;   // Rng(0) fallback state

    localparam S_RST=0, S_SM1=1, S_SM1W=2, S_SM2=3, S_SM2W=4, S_SMW=5,
               S_ID=6, S_IDW=7, S_CLS=8, S_RUN=9, S_SEL=10, S_ACC=11,
               S_COM=12, S_NXT=13, S_HALT=14, S_EVAL=15;

    // ------------------------------------------------------------- memories
    (* ramstyle = "logic" *) reg [2:0]      state_q [0:`N-1];   // 192 bits
    (* ramstyle = "logic" *) reg [`P*8-1:0] nmap    [0:`K-1];   // node per lane
    reg [`P*16-1:0] edge_mem [0:`K*`SLOTS-1];                   // M9K, wide
    reg [15:0]      rom      [0:`ROMWORDS-1];                   // M9K
    reg [63:0]      rng_mem  [0:`N-1];                          // M9K, dual port

    initial begin
        $readmemh("fab_nodew.hex", nmap);
        $readmemh("fab_edge.hex",  edge_mem);
        $readmemh("rom.hex",       rom);
    end

    assign probe_state = state_q[probe_addr[5:0]];

    // 8-entry cosine table at C = 7 (cbits = 4): round(7*cos(2*pi*j/8))
    function signed [8:0] ctab(input [2:0] j);
        case (j)
            3'd0: ctab =  9'sd7;   3'd1: ctab =  9'sd5;
            3'd2: ctab =  9'sd0;   3'd3: ctab = -9'sd5;
            3'd4: ctab = -9'sd7;   3'd5: ctab = -9'sd5;
            3'd6: ctab =  9'sd0;   default: ctab = 9'sd5;
        endcase
    endfunction

    // -------------------------------------------------------- shared PRNG
    // Request: assert rng_req with rng_node. The state is read that cycle,
    // advanced and written back the next, and the product returns tagged three
    // cycles after that. Two requests for one node are never in flight
    // together: within a class the P nodes are distinct, and a lane's second
    // draw is separated from its first by the whole edge phase.
    reg         rng_req,   rng_req_d;
    reg [7:0]   rng_node,  rng_node_d;
    reg [3:0]   rng_tag,   rng_tag_d;
    reg [63:0]  rng_q;
    reg         sm_req, sm_write;
    reg [7:0]   sm_node;
    reg [63:0]  sm_a, sm_b, sm_state;

    wire [63:0] x1 = rng_q ^ (rng_q >> 12);
    wire [63:0] x2 = x1 ^ (x1 << 25);
    wire [63:0] s3 = x2 ^ (x2 >> 27);

    wire        mul_v_i = rng_req_d | sm_req;
    wire [63:0] mul_a_i = rng_req_d ? s3   : sm_a;
    wire [63:0] mul_b_i = rng_req_d ? MULT : sm_b;
    wire [3:0]  mul_t_i = rng_req_d ? rng_tag_d : 4'd15;

    wire        mo_v;
    wire [3:0]  mo_tag;
    wire [63:0] mo_p;
    cs_mul64 mul (.clk(clk), .in_valid(mul_v_i), .in_tag(mul_t_i),
                  .a(mul_a_i), .b(mul_b_i),
                  .out_valid(mo_v), .out_tag(mo_tag), .p(mo_p));

    always @(posedge clk) begin
        rng_q      <= rng_mem[rng_node[5:0]];
        rng_req_d  <= rng_req;
        rng_node_d <= rng_node;
        rng_tag_d  <= rng_tag;
        if (rng_req_d)     rng_mem[rng_node_d[5:0]] <= s3;
        else if (sm_write) rng_mem[sm_node[5:0]]    <= sm_state;
    end

    // ------------------------------------------------------ class datapath
    reg [3:0]   fsm;
    reg [3:0]   kcls;                   // current colour class
    reg [7:0]   nid   [0:`P-1];         // this class's node per lane
    reg [2:0]   cur   [0:`P-1];
    reg signed [15:0] dup  [0:`P-1];    // Delta-E for the +1 proposal
    reg signed [15:0] ddn  [0:`P-1];    // Delta-E for the -1 proposal
    reg signed [15:0] dsel [0:`P-1];
    reg         d1    [0:`P-1];         // draw 1, bit 63: 0 -> +1, 1 -> -1
    reg [2:0]   prop  [0:`P-1];
    reg [15:0]  thr   [0:`P-1];
    reg [15:0]  d2    [0:`P-1];
    reg         needs [0:`P-1];         // this lane drew for acceptance

    reg [7:0]  vsel;                    // seeding node counter
    reg [63:0] sm, smz;
    reg [4:0]  ri, si, ec, pend;
    reg [15:0] edge_addr, rom_base;
    reg [15:0] rom_q;
    reg        rom_v_d;
    reg [3:0]  rom_tag_d;

    wire [`P*8-1:0] nrow = nmap[kcls[2:0]];

    reg [`P*16-1:0] edge_q;
    always @(posedge clk) edge_q <= edge_mem[edge_addr];

    // dsel is signed and DMAX is a plain constant, so both comparisons below
    // are signed; a signed/unsigned slip here would clamp a negative Delta-E
    // to DMAX and silently reject moves the reference accepts.
    wire signed [15:0] dmax_s  = `DMAX;
    wire signed [15:0] dsel_si = dsel[si[2:0]];
    wire        [15:0] dclamp  = (dsel_si > dmax_s) ? dmax_s[15:0] : dsel_si[15:0];
    wire        [15:0] rom_a   = rom_base + dclamp;      // combinational address
    always @(posedge clk) rom_q <= rom[rom_a];

    // The edge path, in three registered stages. As one combinational chain --
    // memory out, neighbour-state lookup, cosine table, multiply, accumulate --
    // it measured 21.0 ns and missed a 20 ns period by 1.05 at the hot corner.
    // The stages cost two cycles per class and nothing in class-step time,
    // because the RNG chain is longer than the edge chain either way.
    //   ev1: edge word out of the memory
    //   ev2: neighbour state resolved, cosine differences taken
    //   ev3: multiplied by J and accumulated
    wire [7:0]         nid_w [0:`P-1];
    wire [15:0]        ew    [0:`P-1];
    wire               ef    [0:`P-1];
    wire signed [6:0]  eJ    [0:`P-1];
    wire [7:0]         enb   [0:`P-1];
    wire [2:0]         sj    [0:`P-1];

    reg signed [6:0]  eJ_r [0:`P-1];
    reg signed [5:0]  du_r [0:`P-1];      // ctab differences, range -14 .. 14
    reg signed [5:0]  dd_r [0:`P-1];
    reg               ev1, ev2;

    genvar gp;
    generate
        for (gp = 0; gp < `P; gp = gp + 1) begin : lane
            assign nid_w[gp] = nrow[8*gp +: 8];
            assign ew[gp]    = edge_q[16*gp +: 16];
            assign ef[gp]    = ew[gp][15];
            assign eJ[gp]    = ew[gp][14:8];
            assign enb[gp]   = ew[gp][7:0];
            assign sj[gp]    = ef[gp] ? 3'd0 : state_q[enb[gp][5:0]];
        end
    endgenerate

    integer j;
    always @(posedge clk) begin
        for (j = 0; j < `P; j = j + 1) begin
            eJ_r[j] <= eJ[j];
            du_r[j] <= ctab(cur[j] + 3'd1 - sj[j]) - ctab(cur[j] - sj[j]);
            dd_r[j] <= ctab(cur[j] + 3'd7 - sj[j]) - ctab(cur[j] - sj[j]);
        end
    end

    // Both phases end when their last tagged draw has returned; the memory
    // pipelines drain strictly sooner, so one condition covers both.
    // ------------------------------------------------- the success detector
    // Strict index readout (exp 52's tie convention), then the exp-45
    // criterion: solved iff EVERY cluster's readout majority is down. The
    // detector is generated as contiguous equal blocks, and the generator
    // refuses to emit vectors for a family where that is false -- so this is
    // a checked property of the landscape, not an assumption of the RTL.
    wire [`N-1:0] down_v;
    genvar gv, gc;
    generate
        for (gv = 0; gv < `N; gv = gv + 1) begin : rdout
            assign down_v[gv] = (state_q[gv] >= `DOWN_LO) && (state_q[gv] <= `DOWN_HI);
        end
    endgenerate

    function [7:0] popc(input [`CLUSZ-1:0] x);
        integer b;
        begin
            popc = 8'd0;
            for (b = 0; b < `CLUSZ; b = b + 1) popc = popc + {7'd0, x[b]};
        end
    endfunction

    wire [`NCLU-1:0] clu_down;
    generate
        for (gc = 0; gc < `NCLU; gc = gc + 1) begin : clu
            assign clu_down[gc] = popc(down_v[gc*`CLUSZ +: `CLUSZ]) >= `MAJ;
        end
    endgenerate
    wire solved_w = &clu_down;

    reg [63:0] cur_seed;
    reg [31:0] run_idx;

    wire lane_ret = mo_v && (mo_tag < `P);
    wire run_done = (ec >= `SLOTS + 3) && (ri == `P) && (pend == 0);
    wire acc_done = (si == `P) && (pend == 0) && !rom_v_d;

    integer i;

    always @(posedge clk) begin
        rng_req  <= 1'b0;
        sm_req   <= 1'b0;
        sm_write <= 1'b0;
        rom_v_d  <= 1'b0;

        if (rst) begin
            fsm <= S_SM1; vsel <= 8'd0; sm <= seed; kcls <= 4'd0;
            sweep_count <= 16'd0; done <= 1'b0; cycles <= 32'd0;
            rom_base <= 16'd0; pend <= 5'd0;
            cur_seed <= seed; run_idx <= 32'd0;
            runs <= 32'd0; solves <= 32'd0; solve_vec <= 32'd0;
            total_cycles <= 48'd0;
        end else begin
            if (fsm != S_HALT) total_cycles <= total_cycles + 48'd1;
            if (fsm >= S_CLS && fsm != S_HALT) cycles <= cycles + 32'd1;

            // capture returns wherever they land
            if (lane_ret) begin
                if (fsm == S_RUN) d1[mo_tag[2:0]] <= mo_p[63];
                else              d2[mo_tag[2:0]] <= mo_p[63:48];
                pend <= pend - 5'd1;
            end
            if (rom_v_d) thr[rom_tag_d[2:0]] <= rom_q;

            case (fsm)
            // ---- per-node stream seeding: sm += GAMMA, two splitmix rounds
            S_SM1: begin
                sm     <= sm + `GAMMA;
                sm_req <= 1'b1;
                sm_a   <= (sm + `GAMMA) ^ ((sm + `GAMMA) >> 30);
                sm_b   <= SM_C1;
                fsm    <= S_SM1W;
            end
            S_SM1W: if (mo_v) begin smz <= mo_p; fsm <= S_SM2; end
            S_SM2: begin
                sm_req <= 1'b1;
                sm_a   <= smz ^ (smz >> 27);
                sm_b   <= SM_C2;
                fsm    <= S_SM2W;
            end
            S_SM2W: if (mo_v) begin smz <= mo_p ^ (mo_p >> 31); fsm <= S_SMW; end
            S_SMW: begin
                sm_write <= 1'b1;
                sm_node  <= vsel;
                sm_state <= (smz == 64'd0) ? RNGDEF : smz;
                vsel     <= (vsel == `N-1) ? 8'd0 : vsel + 8'd1;
                fsm      <= (vsel == `N-1) ? S_ID : S_SM1;
            end
            // ---- one draw per node fixes the initial state: c[v] = draw >> 61
            S_ID: begin
                rng_req  <= 1'b1;
                rng_node <= vsel;
                rng_tag  <= 4'd14;
                fsm      <= S_IDW;
            end
            S_IDW: if (mo_v) begin
                state_q[vsel[5:0]] <= mo_p[63:61];
                vsel <= (vsel == `N-1) ? 8'd0 : vsel + 8'd1;
                fsm  <= (vsel == `N-1) ? S_CLS : S_ID;
                if (vsel == `N-1) kcls <= 4'd0;
            end
            // ---- one colour class
            S_CLS: begin
                for (i = 0; i < `P; i = i + 1) begin
                    nid[i] <= nid_w[i];
                    cur[i] <= state_q[nid_w[i][5:0]];
                    dup[i] <= 16'sd0;
                    ddn[i] <= 16'sd0;
                end
                ri <= 5'd0; ec <= 5'd0; pend <= 5'd0;
                ev1 <= 1'b0; ev2 <= 1'b0;
                edge_addr <= kcls * `SLOTS;         // slot 0, read next cycle
                fsm <= S_RUN;
            end
            S_RUN: begin
                if (ri < `P) begin                   // one RNG request per cycle
                    rng_req  <= 1'b1;
                    rng_node <= nid[ri[2:0]];
                    rng_tag  <= {1'b0, ri[2:0]};
                    ri       <= ri + 5'd1;
                    pend     <= pend + 5'd1 - (lane_ret ? 5'd1 : 5'd0);
                end
                if (ec < `SLOTS)                     // one edge slot per cycle
                    edge_addr <= (kcls * `SLOTS) + ec + 16'd1;
                ev1 <= (ec < `SLOTS);                // an address went out
                ev2 <= ev1;                          // its word is out of memory
                if (ev2)                             // its products are ready
                    for (i = 0; i < `P; i = i + 1) begin
                        dup[i] <= dup[i] + eJ_r[i] * du_r[i];
                        ddn[i] <= ddn[i] + eJ_r[i] * dd_r[i];
                    end
                if (ec < 5'd31) ec <= ec + 5'd1;
                if (run_done) fsm <= S_SEL;
            end
            S_SEL: begin
                for (i = 0; i < `P; i = i + 1) begin
                    prop[i] <= d1[i] ? (cur[i] + 3'd7) : (cur[i] + 3'd1);
                    dsel[i] <= d1[i] ? ddn[i] : dup[i];
                end
                si <= 5'd0; pend <= 5'd0;
                fsm <= S_ACC;
            end
            S_ACC: begin
                if (si < `P) begin
                    rom_v_d        <= (dsel_si > 16'sd0);
                    rom_tag_d      <= {1'b0, si[2:0]};
                    needs[si[2:0]] <= (dsel_si > 16'sd0);
                    if (dsel_si > 16'sd0) begin      // a draw ONLY when the
                        rng_req  <= 1'b1;            // reference would draw
                        rng_node <= nid[si[2:0]];
                        rng_tag  <= {1'b0, si[2:0]};
                        pend     <= pend + 5'd1 - (lane_ret ? 5'd1 : 5'd0);
                    end
                    si <= si + 5'd1;
                end
                if (acc_done) fsm <= S_COM;
            end
            S_COM: begin
                for (i = 0; i < `P; i = i + 1)
                    state_q[nid[i][5:0]] <=
                        (!needs[i] || (d2[i] < thr[i])) ? prop[i] : cur[i];
                fsm <= S_NXT;
            end
            S_NXT: begin
                if (kcls == `K-1) begin
                    kcls <= 4'd0;
                    if (sweep_count == `SWEEPS-1) begin
                        if (restart_en) fsm <= S_EVAL;
                        else begin
                            done <= 1'b1;
                            fsm  <= S_HALT;
                        end
                    end else begin
                        sweep_count <= sweep_count + 16'd1;
                        if (((sweep_count + 16'd1) >> `TSHIFT) != (sweep_count >> `TSHIFT))
                            rom_base <= rom_base + (`DMAX + 1);
                        fsm <= S_CLS;
                    end
                end else begin
                    kcls <= kcls + 4'd1;
                    fsm  <= S_CLS;
                end
            end
            // ---- score this run and start the next from seed + r
            S_EVAL: begin
                runs   <= runs + 32'd1;
                if (solved_w) solves <= solves + 32'd1;
                if (run_idx < 32'd32) solve_vec[run_idx[4:0]] <= solved_w;
                run_idx  <= run_idx + 32'd1;
                cur_seed <= cur_seed + 64'd1;
                sm       <= cur_seed + 64'd1;   // S_SM1 adds GAMMA, as the C++ does
                vsel <= 8'd0; kcls <= 4'd0; sweep_count <= 16'd0;
                rom_base <= 16'd0; cycles <= 32'd0;
                // A run limit freezes the counters at a fixed end state, so the
                // board reports a number to check rather than a moving average
                // to agree with -- and total_cycles then IS the wall clock of
                // exactly the runs the reference timed.
                if (`RUNLIMIT != 0 && (runs + 32'd1) == `RUNLIMIT) begin
                    done <= 1'b1;
                    fsm  <= S_HALT;
                end else fsm <= S_SM1;
            end
            S_HALT: ;
            default: fsm <= S_HALT;
            endcase
        end
    end
endmodule
