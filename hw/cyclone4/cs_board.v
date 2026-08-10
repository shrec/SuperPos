// ============================================================================
// Board bring-up top for the EP4CE6E22C8N core board
// ============================================================================
// The board's pin map is not documented here, so this design is a probe as
// much as a demo. Internal power-on reset (no button needed):
//   LED1  heartbeat, ~1 Hz  -- proves the clock pin assignment is right
//   LED2  sweep_count[11]   -- proves the engine is advancing
//   LED3  sweep_count[13]   -- slower progress bit
//   LED4  done              -- lights when all sweeps have completed
// LEDs on these boards are active-low, so the outputs are inverted.
// ============================================================================
`include "params.vh"

module cs_board (
    input  wire       clk50,
    output wire [3:0] led_n
);
    reg [24:0] beat = 25'd0;
    reg [7:0]  por   = 8'd0;
    wire       rst   = ~por[7];

    always @(posedge clk50) begin
        beat <= beat + 25'd1;
        if (!por[7]) por <= por + 8'd1;
    end

    wire        done;
    wire [15:0] sweep_count;

    cs_engine engine (
        .clk(clk50), .rst(rst), .seed(`SEED), .z_crit(16'd0),
        .probe_addr(8'd0), .probe_state(),
        .done(done), .sweep_count(sweep_count)
    );

    assign led_n = ~{done, sweep_count[13], sweep_count[11], beat[24]};
endmodule
