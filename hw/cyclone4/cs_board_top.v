`include "params.vh"
// Continuous-frame UART: the shifter never idles and there is no handshake --
// the style already proven on this board. Board facts, all measured:
//   clock PIN_91 (CLK4) at 25 MHz; UART TX PIN_33; 115200-8N1.
module top (input wire clk, output wire uart_tx);
    reg [7:0] por = 8'd0;
    wire      rst = ~por[7];
    always @(posedge clk) if (!por[7]) por <= por + 8'd1;

    reg  [7:0]  probe_addr = 8'd0;
    wire [2:0]  probe_state;
    wire        done;
    wire [15:0] sweep_count;
    cs_engine engine (.clk(clk), .rst(rst), .seed(`SEED), .z_crit(16'd0),
                      .probe_addr(probe_addr), .probe_state(probe_state),
                      .done(done), .sweep_count(sweep_count));

    function [7:0] hx(input [3:0] v);
        hx = (v < 4'd10) ? (8'd48 + v) : (8'd87 + v);
    endfunction

    reg [6:0] idx = 7'd0;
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

    localparam DIV = 9'd216;
    reg [8:0] bd = 9'd0;
    reg [3:0] bitc = 4'd0;
    reg [9:0] sh = 10'h3FF;
    assign uart_tx = sh[0];

    always @(posedge clk) begin
        if (bd == DIV) begin
            bd <= 9'd0;
            if (bitc == 4'd9) begin
                bitc <= 4'd0;
                sh   <= {1'b1, ch, 1'b0};
                idx  <= (idx == 7'd77) ? 7'd0 : idx + 7'd1;
                probe_addr <= (idx >= 7'd11 && idx <= 7'd74) ? probe_addr + 8'd1 : 8'd0;
            end else begin
                bitc <= bitc + 4'd1;
                sh   <= {1'b1, sh[9:1]};
            end
        end else bd <= bd + 9'd1;
    end
endmodule
