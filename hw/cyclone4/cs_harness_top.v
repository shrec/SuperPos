// ============================================================================
// Board top for the restart harness -- the fabric as a solver, not a replayer
// ============================================================================
// VERSION_B_PROTOCOL.md section 3: "the fabric carries its own measurement
// loop; the host may configure before and drain after, never mediate during."
// The TTS optimum for this schedule is 256-sweep trajectories, so a solver is
// a restart engine, and a host that touched each run would put its own latency
// inside the number being measured.
//
// Run r uses seed + r, the same sequence the C++ walks, so the board does not
// merely agree with the reference statistically -- it must report the SAME
// solves, on the SAME runs. `solve_vec` carries the first 32 outcomes as bits
// for exactly that comparison; a count alone could match by luck, a 32-bit
// pattern cannot.
//
// The counters are latched at the start of each frame. Without the snapshot
// the UART would sample a 48-bit counter across 45 characters while it
// advances, and report a number that was never true.
// ============================================================================
`include "fab_params.vh"

module top (input wire clk50, output wire uart_tx);
`ifdef LEAN
    localparam [7:0] TAG0 = "L";
`else
    localparam [7:0] TAG0 = "H";
`endif
    reg [7:0] por = 8'd0;
    wire      rst = ~por[7];
    always @(posedge clk50) if (!por[7]) por <= por + 8'd1;

    wire [31:0] runs, solves, solve_vec;
    wire [47:0] total_cycles;

`ifdef LEAN
    cs_fabric_lean fabric (.clk(clk50), .rst(rst), .seed(`SEED), .restart_en(1'b1),
`else
    cs_fabric fabric (.clk(clk50), .rst(rst), .seed(`SEED), .restart_en(1'b1),
`endif
                      .probe_addr(8'd0), .probe_state(), .done(),
                      .sweep_count(), .cycles(),
                      .runs(runs), .solves(solves), .solve_vec(solve_vec),
                      .total_cycles(total_cycles));

    reg [31:0] s_runs, s_solves, s_vec;
    reg [47:0] s_cyc;

    reg [6:0] idx = 7'd0;

    function [7:0] hx(input [3:0] v);
        hx = (v < 4'd10) ? (8'd48 + v) : (8'd87 + v);
    endfunction

    wire [7:0] ch =
        (idx == 7'd0)  ? TAG0 : (idx == 7'd1) ? "R" : (idx == 7'd2) ? "N" :
        (idx == 7'd3)  ? " " :
        (idx <  7'd12) ? hx(s_runs   >> ((7'd11 - idx) * 4)) :
        (idx == 7'd12) ? " " :
        (idx <  7'd21) ? hx(s_solves >> ((7'd20 - idx) * 4)) :
        (idx == 7'd21) ? " " :
        (idx <  7'd30) ? hx(s_vec    >> ((7'd29 - idx) * 4)) :
        (idx == 7'd30) ? " " :
        (idx <  7'd43) ? hx(s_cyc    >> ((7'd42 - idx) * 4)) :
        (idx == 7'd43) ? 8'h0D : 8'h0A;

    localparam DIV = 10'd433;   // 115200 from 50 MHz
    reg [9:0] bd   = 10'd0;
    reg [3:0] bitc = 4'd0;
    reg [9:0] sh   = 10'h3FF;
    reg [2:0] idle = 3'd4;
    assign uart_tx = sh[0];

    always @(posedge clk50) begin
        if (bd == DIV) begin
            bd <= 10'd0;
            if (idle != 3'd0) begin
                idle <= idle - 3'd1;
                sh   <= 10'h3FF;                 // hold the line high
                if (idle == 3'd1) begin
                    if (idx == 7'd0) begin       // one coherent snapshot
                        s_runs   <= runs;
                        s_solves <= solves;
                        s_vec    <= solve_vec;
                        s_cyc    <= total_cycles;
                    end
                    sh   <= {1'b1, ch, 1'b0};
                    bitc <= 4'd0;
                    idx  <= (idx == 7'd44) ? 7'd0 : idx + 7'd1;
                end
            end else if (bitc == 4'd9) begin
                idle <= 3'd4;
                sh   <= 10'h3FF;
            end else begin
                bitc <= bitc + 4'd1;
                sh   <= {1'b1, sh[9:1]};
            end
        end else bd <= bd + 10'd1;
    end
endmodule
