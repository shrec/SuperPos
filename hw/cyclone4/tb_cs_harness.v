// ============================================================================
// Harness bench: the restart controller must reproduce WHICH runs solve
// ============================================================================
// The fabric is already bit-exact for one schedule (tb_cs_fabric). What this
// adds is the restart path: re-seeding from seed + r on chip, re-initialising
// 64 streams and 64 states, and scoring with the on-chip detector.
//
// The check is deliberately sharper than a solve count. Run r uses seed + r,
// the same sequence `nspc_parallel_fabric --solvecount` walks, so the bench
// compares a 32-bit pattern of WHICH runs solved. A count can agree by luck;
// a pattern cannot, and a detector with an off-by-one in its majority or a
// re-seeding path that drifted by one run would both show here and in nothing
// else.
// ============================================================================
`timescale 1ns/1ps
`include "fab_params.vh"

module tb_cs_harness;
    reg clk = 1'b0, rst = 1'b1;
    wire [31:0] runs, solves, solve_vec;
    wire [47:0] total_cycles;

    always #5 clk = ~clk;

    cs_fabric dut (.clk(clk), .rst(rst), .seed(`SEED), .restart_en(1'b1),
                   .probe_addr(8'd0), .probe_state(), .done(),
                   .sweep_count(), .cycles(),
                   .runs(runs), .solves(solves), .solve_vec(solve_vec),
                   .total_cycles(total_cycles));

    // The expected pattern is supplied by the reference, not hard-coded here.
    reg [31:0] want_vec;
    integer    want_solves, want_runs, f, r;

    initial begin
        f = $fopen("fab_expect.txt", "r");
        if (f == 0) begin $display("HARNESS FAIL: no fab_expect.txt"); $finish; end
        r = $fscanf(f, "%d %d %h", want_runs, want_solves, want_vec);
        $fclose(f);

        repeat (4) @(posedge clk);
        rst <= 1'b0;
        wait (runs == want_runs);
        @(posedge clk);

        $display("board runs %0d solves %0d vec %08h", runs, solves, solve_vec);
        $display("want  runs %0d solves %0d vec %08h", want_runs, want_solves, want_vec);
        $display("cycles: total %0d, per run %0d, seconds at 50 MHz %0d.%03d",
                 total_cycles, total_cycles / runs,
                 total_cycles / 50000000, (total_cycles / 50000) % 1000);
        if (solves == want_solves && solve_vec == want_vec)
            $display("HARNESS PASS: same runs solve, on chip and in the reference");
        else
            $display("HARNESS FAIL");
        $finish;
    end
endmodule
