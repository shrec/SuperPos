// ============================================================================
// Board top level for Cyclone IV E (EP4CE6/EP4CE10 class, IDCODE 0x020F10DD)
// ============================================================================
// Wraps the verified version-A engine for synthesis: a 50 MHz board clock, a
// reset button, and LEDs showing progress. Nothing here touches the dynamics
// -- the engine is the module proven bit-for-bit equal to the C++ reference.
// ============================================================================
`include "params.vh"

module cs_top (
    input  wire       clk50,
    input  wire       rst_n,      // active-low push button
    output wire [7:0] led
);
    wire        done;
    wire [15:0] sweep_count;
    wire [2:0]  probe_state;
    reg  [7:0]  probe_addr = 8'd0;
    reg  [23:0] slow = 24'd0;

    cs_engine engine (
        .clk(clk50), .rst(~rst_n), .seed(`SEED), .z_crit(16'd0),
        .probe_addr(probe_addr), .probe_state(probe_state),
        .done(done), .sweep_count(sweep_count)
    );

    // walk the probe slowly so the LEDs show live state, and show progress
    always @(posedge clk50) begin
        slow <= slow + 24'd1;
        if (slow == 24'd0) probe_addr <= probe_addr + 8'd1;
    end

    assign led = done ? {probe_state, 5'b0} : sweep_count[12:5];
endmodule
