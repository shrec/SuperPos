// 115200-8N1 transmitter from a 50 MHz clock (divisor 434).
module cs_uart #(parameter DIV = 434) (
    input  wire       clk,
    input  wire       rst,
    input  wire [7:0] data,
    input  wire       send,
    output reg        busy = 1'b0,
    output reg        tx   = 1'b1
);
    reg [15:0] cnt = 16'd0;
    reg [3:0]  bit_i = 4'd0;
    reg [9:0]  shifter = 10'h3FF;

    always @(posedge clk) begin
        if (rst) begin
            busy <= 1'b0; tx <= 1'b1; cnt <= 16'd0; bit_i <= 4'd0;
        end else if (!busy) begin
            tx <= 1'b1;
            if (send) begin
                shifter <= {1'b1, data, 1'b0};   // stop, data, start
                busy <= 1'b1; cnt <= 16'd0; bit_i <= 4'd0;
            end
        end else begin
            if (cnt == DIV - 1) begin
                cnt <= 16'd0;
                tx  <= shifter[0];
                shifter <= {1'b1, shifter[9:1]};
                if (bit_i == 4'd9) busy <= 1'b0;
                bit_i <= bit_i + 4'd1;
            end else cnt <= cnt + 16'd1;
        end
    end
endmodule
