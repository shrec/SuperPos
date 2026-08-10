// ============================================================================
// Bring-up top with UART readout -- the board's own USB-serial is the channel
// ============================================================================
// Pin map from the board documentation (iot-kmutnb EP4CE6 core board):
//   CLK = PIN_24, UART TX = PIN_10, UART RX = PIN_23,
//   LEDs = PIN_1/2/3/7/11, active-low.
// Output is plain text on /dev/ttyUSB0 at 115200-8N1:
//
//     NSPC <sweep_count hex> <done> <first 8 node states>
//
// LEDs keep the heartbeat so the clock assignment is visible without a host.
// ============================================================================
`include "params.vh"

module cs_board_uart (
    input  wire       clk50,
    output wire [4:0] led_n,
    output wire       uart_tx
);
    reg [24:0] beat = 25'd0;
    reg [7:0]  por  = 8'd0;
    wire       rst  = ~por[7];
    always @(posedge clk50) begin
        beat <= beat + 25'd1;
        if (!por[7]) por <= por + 8'd1;
    end

    reg  [7:0]  probe_addr = 8'd0;
    wire [2:0]  probe_state;
    wire        done;
    wire [15:0] sweep_count;

    cs_engine engine (
        .clk(clk50), .rst(rst), .seed(`SEED), .z_crit(16'd0),
        .probe_addr(probe_addr), .probe_state(probe_state),
        .done(done), .sweep_count(sweep_count)
    );

    // message assembly
    function [7:0] hexchar(input [3:0] v);
        hexchar = (v < 4'd10) ? (8'd48 + v) : (8'd55 + v);
    endfunction

    reg [7:0]  ch;
    reg        send = 1'b0;
    wire       busy;
    wire       tx;
    reg [4:0]  idx = 5'd0;
    reg [21:0] gap = 22'd0;

    cs_uart uart (.clk(clk50), .rst(rst), .data(ch), .send(send),
                  .busy(busy), .tx(tx));

    always @(posedge clk50) begin
        send <= 1'b0;
        if (rst) begin
            idx <= 5'd0; gap <= 22'd0; probe_addr <= 8'd0;
        end else if (gap != 22'd0) begin
            gap <= gap - 22'd1;
        end else if (!busy && !send) begin
            case (idx)
                5'd0:  ch <= "N";
                5'd1:  ch <= "S";
                5'd2:  ch <= "P";
                5'd3:  ch <= "C";
                5'd4:  ch <= " ";
                5'd5:  ch <= hexchar(sweep_count[15:12]);
                5'd6:  ch <= hexchar(sweep_count[11:8]);
                5'd7:  ch <= hexchar(sweep_count[7:4]);
                5'd8:  ch <= hexchar(sweep_count[3:0]);
                5'd9:  ch <= " ";
                5'd10: ch <= done ? "D" : "-";
                5'd11: ch <= " ";
                5'd12, 5'd13, 5'd14, 5'd15,
                5'd16, 5'd17, 5'd18, 5'd19: ch <= hexchar({1'b0, probe_state});
                5'd20: ch <= 8'h0D;
                default: ch <= 8'h0A;
            endcase
            send <= 1'b1;
            if (idx >= 5'd12 && idx <= 5'd19) probe_addr <= probe_addr + 8'd1;
            if (idx == 5'd21) begin
                idx <= 5'd0;
                probe_addr <= 8'd0;
                gap <= 22'd2500000;          // ~50 ms between lines
            end else idx <= idx + 5'd1;
        end
    end

    assign uart_tx = tx;
    assign led_n   = ~{tx, done, sweep_count[13], sweep_count[11], beat[24]};
endmodule
