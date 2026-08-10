// ============================================================================
// Stage-1 bench: the fabric against the chromatic C++ reference, bit for bit
// ============================================================================
// VERSION_B_PROTOCOL.md section 1: "a fabric that has not passed stage 1 has
// no stage 2". This bench is that gate. It checks the register file at TWO
// depths -- 1/8 of the schedule and all of it -- because a fabric that only
// matches at the end could be matching by thermodynamic coincidence rather
// than by executing the same chain; a mid-schedule match at a hot plateau,
// where trajectories have not yet collapsed, cannot happen by luck.
//
// It also reports the cycle cost, which is the input to stage 2 and is
// reported here only as a count, never as a ratio.
// ============================================================================
`timescale 1ns/1ps
`include "fab_params.vh"

module tb_cs_fabric;
    reg clk = 1'b0, rst = 1'b1;
    reg [7:0] probe = 8'd0;
    wire [2:0] pstate;
    wire done;
    wire [15:0] sweep_count;
    wire [31:0] cycles;

    always #5 clk = ~clk;

    // restart_en low: this bench measures ONE schedule against the golden
    // registers, which is what stage 1 is. The harness has its own bench.
    cs_fabric dut (.clk(clk), .rst(rst), .seed(`SEED), .restart_en(1'b0),
                   .probe_addr(probe), .probe_state(pstate), .done(done),
                   .sweep_count(sweep_count), .cycles(cycles),
                   .runs(), .solves(), .solve_vec(), .total_cycles());

    reg [3:0] gold     [0:`N-1];
    reg [3:0] gold_mid [0:`N-1];
    reg [2:0] snap_mid [0:`N-1];
    integer v, bad_mid, bad_fin, i;
    reg [15:0] prev_sweep;
    reg        got_mid;
    integer cyc_mid;
    // Seeding is a restart's fixed cost, and the TTS optimum is 256-sweep
    // trajectories, so it is charged to the measurement rather than hidden
    // outside it: 64 splitmix64 streams plus 64 initial draws, once per run.
    integer cyc_seed;
    reg     seeded;
    // Where the class step spends itself. Measured, not reasoned about: the
    // question "what would make this fabric faster" has a different answer
    // depending on whether the RNG chain or the edge fetch dominates, and
    // that is a fact about this FSM, not an intuition.
    integer st_cls, st_run, st_sel, st_acc, st_com, st_nxt;
    always @(posedge clk) begin
        if (rst) begin
            st_cls <= 0; st_run <= 0; st_sel <= 0;
            st_acc <= 0; st_com <= 0; st_nxt <= 0;
        end else case (dut.fsm)
            4'd8:  st_cls <= st_cls + 1;
            4'd9:  st_run <= st_run + 1;
            4'd10: st_sel <= st_sel + 1;
            4'd11: st_acc <= st_acc + 1;
            4'd12: st_com <= st_com + 1;
            4'd13: st_nxt <= st_nxt + 1;
            default: ;
        endcase
    end
    always @(posedge clk) begin
        if (rst) begin cyc_seed <= 0; seeded <= 1'b0; end
        else if (!seeded) begin
            cyc_seed <= cyc_seed + 1;
            if (dut.fsm == 4'd8) seeded <= 1'b1;
        end
    end

    initial begin
        $readmemh("fab_gold.hex",     gold);
        $readmemh("fab_gold_mid.hex", gold_mid);
    end

    // snapshot the register file the moment sweep MID has completed
    localparam MID = `SWEEPS / 8;
    always @(posedge clk) begin
        if (rst) begin prev_sweep <= 16'd0; got_mid <= 1'b0; end
        else begin
            if (!got_mid && sweep_count == MID && prev_sweep != MID) begin
                got_mid <= 1'b1;
                cyc_mid <= cycles;
                for (i = 0; i < `N; i = i + 1) snap_mid[i] <= dut.state_q[i];
            end
            prev_sweep <= sweep_count;
        end
    end

    initial begin
        repeat (4) @(posedge clk);
        rst <= 1'b0;
        wait (done === 1'b1);
        @(posedge clk);

        bad_mid = 0;
        for (v = 0; v < `N; v = v + 1)
            if (snap_mid[v] !== gold_mid[v][2:0]) bad_mid = bad_mid + 1;
        bad_fin = 0;
        for (v = 0; v < `N; v = v + 1) begin
            probe = v[7:0];
            #1;
            if (pstate !== gold[v][2:0]) bad_fin = bad_fin + 1;
        end

        $write("RTL  mid  ");
        for (v = 0; v < `N; v = v + 1) $write("%0x", snap_mid[v]);
        $write("\nGOLD mid  ");
        for (v = 0; v < `N; v = v + 1) $write("%0x", gold_mid[v][2:0]);
        $write("\nRTL  fin  ");
        for (v = 0; v < `N; v = v + 1) begin probe = v[7:0]; #1; $write("%0x", pstate); end
        $write("\nGOLD fin  ");
        for (v = 0; v < `N; v = v + 1) $write("%0x", gold[v][2:0]);
        $write("\n");

        $display("mismatches: mid %0d/%0d at sweep %0d, final %0d/%0d at sweep %0d",
                 bad_mid, `N, MID, bad_fin, `N, `SWEEPS);
        $display("cycles: seeding %0d, to mid %0d, total %0d, per sweep %0d.%02d, per node-update %0d.%02d",
                 cyc_seed, cyc_mid, cycles,
                 cycles / `SWEEPS, (100 * cycles / `SWEEPS) % 100,
                 cycles / (`SWEEPS * `N), (100 * cycles / (`SWEEPS * `N)) % 100);
        $display("class-step budget over %0d steps: CLS %0d.%02d RUN %0d.%02d SEL %0d.%02d ACC %0d.%02d COM %0d.%02d NXT %0d.%02d cycles",
                 `SWEEPS * `K,
                 st_cls/(`SWEEPS*`K), (100*st_cls/(`SWEEPS*`K))%100,
                 st_run/(`SWEEPS*`K), (100*st_run/(`SWEEPS*`K))%100,
                 st_sel/(`SWEEPS*`K), (100*st_sel/(`SWEEPS*`K))%100,
                 st_acc/(`SWEEPS*`K), (100*st_acc/(`SWEEPS*`K))%100,
                 st_com/(`SWEEPS*`K), (100*st_com/(`SWEEPS*`K))%100,
                 st_nxt/(`SWEEPS*`K), (100*st_nxt/(`SWEEPS*`K))%100);
        if (bad_mid == 0 && bad_fin == 0)
            $display("STAGE 1 PASS: fabric == chromatic reference, bit for bit");
        else
            $display("STAGE 1 FAIL");
        $finish;
    end
endmodule
