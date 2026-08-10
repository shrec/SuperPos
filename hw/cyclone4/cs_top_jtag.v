// ============================================================================
// Board top, JTAG-observed: no board documentation required
// ============================================================================
// The dev board's pin map is unknown, so this top exposes the engine entirely
// through In-System Sources and Probes -- reset and the probe address are
// driven over JTAG, and done / sweep_count / probe_state are read back over
// JTAG. The only physical pin the design needs is the clock.
//
//   source[0]   = reset (active high)
//   source[8:1] = probe address (which node's state to observe)
//   probe[0]    = done
//   probe[16:1] = sweep_count
//   probe[19:17]= state of the addressed node
// ============================================================================
`include "params.vh"

module cs_top_jtag (
    input wire clk50
);
    wire [19:0] probe_bus;
    wire [8:0]  source_bus;

    wire        rst        = source_bus[0];
    wire [7:0]  probe_addr = source_bus[8:1];
    wire        done;
    wire [15:0] sweep_count;
    wire [2:0]  probe_state;

    cs_engine engine (
        .clk(clk50), .rst(rst), .seed(`SEED), .z_crit(16'd0),
        .probe_addr(probe_addr), .probe_state(probe_state),
        .done(done), .sweep_count(sweep_count)
    );

    assign probe_bus = {probe_state, sweep_count, done};

    altsource_probe #(
        .sld_auto_instance_index ("YES"),
        .sld_instance_index      (0),
        .instance_id             ("CSU"),
        .probe_width             (20),
        .source_width            (9),
        .source_initial_value    ("1"),      // hold reset until released
        .enable_metastability    ("NO")
    ) issp (
        .probe  (probe_bus),
        .source (source_bus)
    );
endmodule
