`include "params.vh"
// Continuous-frame UART: the shifter never idles and there is no handshake --
// the style already proven on this board. Board facts, all measured:
//   clock PIN_91 (CLK4) at 25 MHz; UART TX PIN_33; 115200-8N1.
module top (input wire clk100, output wire uart_tx);
    // The board oscillator is 100 MHz and the engine's 64x64 PRNG multiply
    // needs ~20 ns, so the fabric runs on a divided 25 MHz clock -- the rate
    // at which timing closed with 19.7 ns of slack.
    reg [1:0] cdiv = 2'd0;
    always @(posedge clk100) cdiv <= cdiv + 2'd1;
    wire clk = cdiv[1];
    reg [7:0] por = 8'd0;
    wire      rst = ~por[7];
    always @(posedge clk) if (!por[7]) por <= por + 8'd1;

    wire [7:0]  probe_addr = (idx >= 7'd12 && idx <= 7'd75)
                              ? (idx - 7'd12) : 8'd0;
    wire [2:0]  probe_state;
    wire        done;
    wire [15:0] sweep_count;
    cs_engine engine (.clk(clk), .rst(rst), .seed(`SEED), .z_crit(16'd0),
                      .probe_addr(probe_addr), .probe_state(probe_state),
                      .done(done), .sweep_count(sweep_count));

    reg [6:0] idx = 7'd0;

    function [7:0] hx(input [3:0] v);
        hx = (v < 4'd10) ? (8'd48 + v) : (8'd87 + v);
    endfunction

    wire [7:0] ch =
        (idx == 7'd0) ? "N" : (idx == 7'd1) ? "S" : (idx == 7'd2) ? "P" :
        (idx == 7'd3) ? "C" : (idx == 7'd4) ? " " :
        (idx == 7'd5) ? hx(sweep_count[15:12]) :
        (idx == 7'd6) ? hx(sweep_count[11:8])  :
        (idx == 7'd7) ? hx(sweep_count[7:4])   :
        (idx == 7'd8) ? hx(sweep_count[3:0])   :
        (idx == 7'd9) ? " " :
        (idx == 7'd10) ? (done ? "D" : "-") :
        (idx == 7'd11) ? " " :
        (idx == 7'd76) ? 8'h0D :
        (idx == 7'd77) ? 8'h0A : hx({1'b0, probe_state});

    // Frames are separated by four idle bit-times. Without that gap the
    // stream is continuous and a receiver can lock onto any bit boundary --
    // which is exactly why the same bitstream decoded as 0x2a on one run and
    // 0x08 on another. The idle period makes the framing unambiguous.
    localparam DIV = 10'd216;   // 115200 from 25 MHz
    reg [9:0]  bd   = 10'd0;
    reg [3:0]  bitc = 4'd0;
    reg [9:0]  sh   = 10'h3FF;
    reg [2:0]  idle = 3'd4;
    assign uart_tx = sh[0];

    always @(posedge clk) begin
        if (bd == DIV) begin
            bd <= 10'd0;
            if (idle != 3'd0) begin
                idle <= idle - 3'd1;
                sh   <= 10'h3FF;                 // hold the line high
                if (idle == 3'd1) begin
                    sh   <= {1'b1, ch, 1'b0};    // start the next frame
                    bitc <= 4'd0;
                    idx  <= (idx == 7'd77) ? 7'd0 : idx + 7'd1;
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
