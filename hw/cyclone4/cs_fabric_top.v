// ============================================================================
// Board top for the chromatic fabric -- EP4CE6E22C8N core board
// ============================================================================
// Board facts, all measured and recorded in BOARD_NOTES.md: oscillator on
// PIN_91 (CLK4) at 50 MHz, UART TX on PIN_11, no LEDs used.
//
// The fabric runs on the UNDIVIDED oscillator. Version A could not: its 64x64
// PRNG multiply was combinational and missed setup by 10.7 ns, so it ran on
// osc/4. Cutting that multiply into three registered stages and sharing one
// copy across the lanes is what buys the full clock back -- so the fabric is
// faster per cycle AND has more cycles, and the two effects are separate and
// separately reported.
//
// The frame carries the cycle count as well as the states, because the cycle
// count is the measurement and reading it off a scope or inferring it from a
// stopwatch would be a worse instrument than the chip's own counter.
//
// Frames are separated by four idle bit-times. Without that gap a receiver can
// lock onto any bit boundary and onto aliased baud rates, and returns a
// stable, repeatable rotation of the truth -- the trap that produced three
// confident wrong readings of this board.
// ============================================================================
`include "fab_params.vh"

module top (input wire clk50, output wire uart_tx);
    reg [7:0] por = 8'd0;
    wire      rst = ~por[7];
    always @(posedge clk50) if (!por[7]) por <= por + 8'd1;

    wire [7:0]  probe_addr = (idx >= 7'd21 && idx <= 7'd84) ? (idx - 7'd21) : 8'd0;
    wire [2:0]  probe_state;
    wire        done;
    wire [15:0] sweep_count;
    wire [31:0] cycles;

    cs_fabric fabric (.clk(clk50), .rst(rst), .seed(`SEED), .restart_en(1'b0),
                      .probe_addr(probe_addr), .probe_state(probe_state),
                      .done(done), .sweep_count(sweep_count), .cycles(cycles),
                      .runs(), .solves(), .solve_vec(), .total_cycles());

    reg [6:0] idx = 7'd0;

    function [7:0] hx(input [3:0] v);
        hx = (v < 4'd10) ? (8'd48 + v) : (8'd87 + v);
    endfunction

    wire [7:0] ch =
        (idx == 7'd0)  ? "F" : (idx == 7'd1) ? "A" : (idx == 7'd2) ? "B" :
        (idx == 7'd3)  ? " " :
        (idx == 7'd4)  ? hx(sweep_count[15:12]) :
        (idx == 7'd5)  ? hx(sweep_count[11:8])  :
        (idx == 7'd6)  ? hx(sweep_count[7:4])   :
        (idx == 7'd7)  ? hx(sweep_count[3:0])   :
        (idx == 7'd8)  ? " " :
        (idx == 7'd9)  ? (done ? "D" : "-") :
        (idx == 7'd10) ? " " :
        (idx == 7'd11) ? hx(cycles[31:28]) :
        (idx == 7'd12) ? hx(cycles[27:24]) :
        (idx == 7'd13) ? hx(cycles[23:20]) :
        (idx == 7'd14) ? hx(cycles[19:16]) :
        (idx == 7'd15) ? hx(cycles[15:12]) :
        (idx == 7'd16) ? hx(cycles[11:8])  :
        (idx == 7'd17) ? hx(cycles[7:4])   :
        (idx == 7'd18) ? hx(cycles[3:0])   :
        (idx == 7'd19) ? " " :
        (idx == 7'd20) ? " " :
        (idx == 7'd85) ? 8'h0D :
        (idx == 7'd86) ? 8'h0A : hx({1'b0, probe_state});

    localparam DIV = 10'd433;   // 115200 from 50 MHz (434 cycles per bit)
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
                    sh   <= {1'b1, ch, 1'b0};    // start the next frame
                    bitc <= 4'd0;
                    idx  <= (idx == 7'd86) ? 7'd0 : idx + 7'd1;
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
