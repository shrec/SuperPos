// ============================================================================
// Testbench: is the RTL the same computation as the C++ reference?
// ============================================================================
// Loads the golden vectors produced by `nspc_multi --vectors` (same seed,
// same graph, same ROM), runs the engine to completion, and compares every
// node state bit-for-bit at the mid checkpoint (after `MID_SWEEPS full
// sweeps) and at the end. Any divergence anywhere in 8192 sweeps of shared
// randomness almost surely changes these states, so equality here is a very
// strong statement: the FPGA engine IS the reference dynamics.
// ============================================================================
`timescale 1ns/1ps
`include "params.vh"

module tb_cs_engine;
    reg clk = 0, rst = 1;
    wire done;
    wire [15:0] sweep_count;

    cs_engine dut (
        .clk(clk), .rst(rst), .seed(`SEED),
        .z_crit(16'd0), .probe_addr(8'd0), .probe_state(),
        .done(done), .sweep_count(sweep_count)
    );

    always #5 clk = ~clk;

    reg [2:0] golden_mid   [0:`N-1];
    reg [2:0] golden_final [0:`N-1];
    integer i, errors_mid, errors_final;
    reg mid_checked;

    initial begin
        $readmemh("golden_mid.hex",   golden_mid);
        $readmemh("golden_final.hex", golden_final);
        errors_mid = 0; errors_final = 0; mid_checked = 0;
        repeat (4) @(posedge clk);
        rst = 0;
    end

    // Mid checkpoint: the moment the engine begins sweep MID_SWEEPS, the
    // states are those after MID_SWEEPS completed sweeps.
    always @(posedge clk) begin
        if (!rst && !mid_checked && sweep_count == `MID_SWEEPS) begin
            mid_checked = 1;
            for (i = 0; i < `N; i = i + 1)
                if (dut.state_q[i] !== golden_mid[i]) begin
                    errors_mid = errors_mid + 1;
                    if (errors_mid <= 5)
                        $display("MID mismatch node %0d: rtl=%0d golden=%0d",
                                 i, dut.state_q[i], golden_mid[i]);
                end
            $display("mid checkpoint (after %0d sweeps): %0d mismatches of %0d",
                     `MID_SWEEPS, errors_mid, `N);
        end
    end

    initial begin
        wait (done === 1'b1);
        @(posedge clk);
        for (i = 0; i < `N; i = i + 1)
            if (dut.state_q[i] !== golden_final[i]) begin
                errors_final = errors_final + 1;
                if (errors_final <= 5)
                    $display("FINAL mismatch node %0d: rtl=%0d golden=%0d",
                             i, dut.state_q[i], golden_final[i]);
            end
        $display("final (after %0d sweeps): %0d mismatches of %0d",
                 `SWEEPS, errors_final, `N);
        if (errors_mid == 0 && errors_final == 0 && mid_checked)
            $display("EQUIVALENCE PASSED: RTL == C++ reference, bit for bit");
        else
            $display("EQUIVALENCE FAILED");
        $finish;
    end

    // safety net
    initial begin
        #2_000_000_000;
        $display("TIMEOUT before done");
        $finish;
    end
endmodule
