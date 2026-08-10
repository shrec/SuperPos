// ============================================================================
// Collective-State fabric, fast: WGRP slots per cycle, one accumulator
// ============================================================================
// Same chromatic schedule and the same edge datapath as cs_fabric.v, with the
// randomness rebuilt on what experiment 62 measured rather than on what the
// reference happened to use. Three changes, each licensed by a number:
//
//  1. Per-lane 32-bit LFSRs instead of one shared xorshift64*. Exp 62:
//     TTS 19,908 [13,304, 29,935] against the reference's 21,861
//     [14,340, 33,488] -- indistinguishable. The 64x64 output multiply was
//     scrambling bits the dynamics cannot tell apart from three XORs, while
//     consuming 20 of this part's 30 multiplier elements and 87.5% of every
//     class step. Eight lanes now draw in the SAME cycle instead of queueing.
//
//  2. Threshold acceptance instead of a drawn Metropolis test. The ROM row is
//     monotone in Delta-E, so "ROM[dE] > r" is exactly "dE <= cut(t)": 5,408
//     sixteen-bit words, eleven M9K blocks, collapse to 32 nine-bit numbers.
//     This is Dueck and Scheuer's Threshold Accepting (1990), not ours, and it
//     works only in the permissive regime -- at r >= 0.5 the solver never
//     crosses the barrier at all (0 of 400, every schedule length). r is
//     0.0078 here, which exp 62 measured at TTS 22,984 [16,860, 31,488].
//
//  3. Multiply-free seeding. splitmix64 needs two 64x64 multiplies per lane,
//     so a fabric that drops the multiplier for its generator cannot keep it
//     for its seeding. One 64-bit xorshift walk instead, class-major so each
//     wide lane word is filled once rather than read-modify-written: ~100
//     cycles per restart against the reference path's 1,089.
//
// What this does NOT buy is parity. The floor arithmetic in RESEARCH_QUEUE.md
// stands: tying one desktop core needs <= 10.05 cycles per class step and the
// edge fetch alone floors it at 10, so this part cannot win at any
// architecture. It is built because it frees 20 multiplier elements and eleven
// memory blocks for what comes next, and because it is the design the next
// part wants -- debugged on a board whose pin map, flash path and bit-exact
// reference already work.
// ============================================================================
`include "fab_params.vh"

module cs_fabric_fast (
    input  wire        clk,
    input  wire        rst,
    input  wire [63:0] seed,
    input  wire        restart_en,
    input  wire [7:0]  probe_addr,
    output wire [2:0]  probe_state,
    output reg         done,
    output reg  [15:0] sweep_count,
    output reg  [31:0] cycles,
    output reg  [31:0] runs,
    output reg  [31:0] solves,
    output reg  [31:0] solve_vec,
    output reg  [47:0] total_cycles
);
    localparam [31:0] LFSRDEF = 32'h9E3779B9;    // VarRng's zero-state fallback

    localparam S_RST=0, S_SEED=1, S_SW=2, S_ID=3, S_IDW=4, S_CLS=5, S_RUN=6,
               S_SEL=7, S_COM=8, S_NXT=9, S_HALT=10, S_EVAL=11;

    // ------------------------------------------------------------- memories
    (* ramstyle = "logic" *) reg [2:0]      state_q [0:`N-1];
    (* ramstyle = "logic" *) reg [`P*8-1:0] nmap    [0:`K-1];
    (* ramstyle = "logic" *) reg [8:0]      cut     [0:`TLEV-1];   // 32 x 9 bits
    // Forced into M9K. A 16-deep, 640-bit memory is shallow enough that the
    // fitter prefers registers, which is how the wide fetch first came out at
    // 103% of the part; the blocks it needs are the eleven the acceptance ROM
    // gave back, and they are otherwise idle.
    (* ramstyle = "M9K" *)
    reg [`P*`WGRP*16-1:0] edge_mem [0:`K*(`SLOTS/`WGRP)-1];
    (* ramstyle = "M9K, no_rw_check" *)
    reg [`P*32-1:0] lst      [0:`K-1];                             // M9K, lane states

    initial begin
        $readmemh("fab_nodew.hex", nmap);
        $readmemh("fab_edge.hex",  edge_mem);
        $readmemh("fab_cut.hex",   cut);
    end

    assign probe_state = state_q[probe_addr[5:0]];

    function signed [8:0] ctab(input [2:0] j);
        case (j)
            3'd0: ctab =  9'sd7;   3'd1: ctab =  9'sd5;
            3'd2: ctab =  9'sd0;   3'd3: ctab = -9'sd5;
            3'd4: ctab = -9'sd7;   3'd5: ctab = -9'sd5;
            3'd6: ctab =  9'sd0;   default: ctab = 9'sd5;
        endcase
    endfunction

    // xorshift32 (13, 17, 5) and xorshift64 (13, 7, 17) -- the exact forms the
    // C++ VarRng and the class-major seeder use. Pure shifts and XORs: no
    // multiplier, and one instance per lane costs about a hundred cells.
    function [31:0] xs32(input [31:0] x);
        reg [31:0] a, b;
        begin a = x ^ (x << 13); b = a ^ (a >> 17); xs32 = b ^ (b << 5); end
    endfunction
    function [63:0] xs64(input [63:0] x);
        reg [63:0] a, b;
        begin a = x ^ (x << 13); b = a ^ (a >> 7); xs64 = b ^ (b << 17); end
    endfunction

    // ------------------------------------------------------------- control
    reg [3:0]  fsm;
    reg [3:0]  kcls;
    reg [7:0]  nid   [0:`P-1];
    reg [2:0]  cur   [0:`P-1];
    reg signed [15:0] dacc [0:`P-1];
    reg        d1    [0:`P-1];
    reg [2:0]  prop  [0:`P-1];
    reg [31:0] lnew  [0:`P-1];              // advanced lane states, written at COM

    reg [63:0] sm;                          // the seeding master
    reg [4:0]  ri, ec;
    reg [7:0]  sp;                          // seeding lane counter
    reg [`P*32-1:0] srow;                   // the row being filled while seeding
    reg [15:0] edge_addr;
    reg [63:0] cur_seed;
    reg [31:0] run_idx;

    reg [`P*32-1:0] lst_q, lst_wd;
    reg [3:0]       lst_ra, lst_wa;
    reg             lst_we;
    always @(posedge clk) begin
        lst_q <= lst[lst_ra[2:0]];
        if (lst_we) lst[lst_wa[2:0]] <= lst_wd;
    end

    wire [`P*8-1:0] nrow = nmap[kcls[2:0]];
    reg  [`P*`WGRP*16-1:0] edge_q;
    always @(posedge clk) edge_q <= edge_mem[edge_addr];

    // The acceptance test, entire. dsel is signed and cut is non-negative, so
    // this subsumes the "downhill is always taken" branch as well.
    wire [4:0]  t_idx = sweep_count >> `TSHIFT;
    wire signed [15:0] cut_s = {7'd0, cut[t_idx]};

    // ------------------------------------------------- the success detector
    wire [`N-1:0] down_v;
    genvar gv, gc, gp;
    generate
        for (gv = 0; gv < `N; gv = gv + 1) begin : rdout
            assign down_v[gv] = (state_q[gv] >= `DOWN_LO) && (state_q[gv] <= `DOWN_HI);
        end
    endgenerate
    function [7:0] popc(input [`CLUSZ-1:0] x);
        integer b;
        begin
            popc = 8'd0;
            for (b = 0; b < `CLUSZ; b = b + 1) popc = popc + {7'd0, x[b]};
        end
    endfunction
    wire [`NCLU-1:0] clu_down;
    generate
        for (gc = 0; gc < `NCLU; gc = gc + 1) begin : clu
            assign clu_down[gc] = popc(down_v[gc*`CLUSZ +: `CLUSZ]) >= `MAJ;
        end
    endgenerate
    wire solved_w = &clu_down;

    // ------------------------------------------------------ the edge path
    // Unchanged from cs_fabric.v, deliberately: only the randomness and the
    // acceptance move, so a failure here would be a new bug in old logic.
    wire [63:0] sm_next = xs64(sm);
    wire [31:0] sm_lane = (sm_next[31:0] ^ sm_next[63:32]) == 32'd0
                          ? LFSRDEF : (sm_next[31:0] ^ sm_next[63:32]);

    wire [7:0]         nid_w [0:`P-1];
    wire [15:0]        ew    [0:`P*`WGRP-1];
    wire signed [6:0]  eJ    [0:`P*`WGRP-1];
    wire [2:0]         sj    [0:`P*`WGRP-1];
    wire [31:0]        lcur  [0:`P-1];
    wire [31:0]        lnext [0:`P-1];
    reg signed [6:0]  eJ_r  [0:`P*`WGRP-1];
    reg signed [5:0]  dc_r  [0:`P*`WGRP-1];
    reg               ev1, ev2;
    genvar gu;

    generate
        for (gp = 0; gp < `P; gp = gp + 1) begin : lane
            assign nid_w[gp] = nrow[8*gp +: 8];
            assign lcur[gp]  = lst_q[32*gp +: 32];
            assign lnext[gp] = xs32(lcur[gp]);
        end
        for (gu = 0; gu < `WGRP; gu = gu + 1) begin : grp
            for (gp = 0; gp < `P; gp = gp + 1) begin : gl
                assign ew[gu*`P+gp] = edge_q[16*(gu*`P+gp) +: 16];
                assign eJ[gu*`P+gp] = ew[gu*`P+gp][14:8];
                assign sj[gu*`P+gp] = ew[gu*`P+gp][15] ? 3'd0
                                      : state_q[ew[gu*`P+gp][5:0]];
            end
        end
    endgenerate

    integer i, j, u;
    always @(posedge clk) begin
        for (u = 0; u < `WGRP; u = u + 1)
            for (j = 0; j < `P; j = j + 1) begin
                eJ_r[u*`P+j] <= eJ[u*`P+j];
                dc_r[u*`P+j] <= ctab(prop[j] - sj[u*`P+j]) - ctab(cur[j] - sj[u*`P+j]);
            end
    end

    localparam [4:0] GRPC = `SLOTS / `WGRP;   // fetch cycles per class

    // Every lane's WGRP contributions for this cycle, summed combinationally.
    // Widening the fetch moves work from cycles into logic; this sum is where
    // it lands, and it is affordable only because the single accumulator
    // halved the lane arithmetic first.
    reg signed [15:0] csum [0:`P-1];
    integer cu, cp;
    always @* begin
        for (cp = 0; cp < `P; cp = cp + 1) begin
            csum[cp] = 16'sd0;
            for (cu = 0; cu < `WGRP; cu = cu + 1)
                csum[cp] = csum[cp] + eJ_r[cu*`P+cp] * dc_r[cu*`P+cp];
        end
    end

    // The next class's edge address is issued in COM, a cycle earlier than the
    // lean fabric issued it, so the first row is already out of memory when
    // S_CLS runs and the accumulate lands one stage sooner.
    // The drain was two cycles too long: the last accumulate lands at
    // ec = SLOTS+1, so ec = SLOTS+2 and SLOTS+3 did nothing at all. Found by
    // an adversarial audit of the FSM, not by the design failing -- dead
    // cycles are invisible to a correctness bench, which is why they survived
    // three boarded builds.
    wire run_done = (ec >= GRPC + 1);

    always @(posedge clk) begin
        lst_we <= 1'b0;

        if (rst) begin
            fsm <= S_SEED; sm <= (seed == 64'd0) ? 64'h9E3779B97F4A7C15 : seed;
            sp <= 8'd0; kcls <= 4'd0; sweep_count <= 16'd0; done <= 1'b0;
            cycles <= 32'd0; cur_seed <= (seed == 64'd0) ? 64'h9E3779B97F4A7C15 : seed;
            run_idx <= 32'd0; runs <= 32'd0; solves <= 32'd0; solve_vec <= 32'd0;
            total_cycles <= 48'd0;
        end else begin
            if (fsm != S_HALT) total_cycles <= total_cycles + 48'd1;
            if (fsm >= S_CLS && fsm != S_HALT) cycles <= cycles + 32'd1;

            case (fsm)
            // ---- class-major seeding: one 64-bit xorshift step per lane
            S_SEED: begin
                sm <= sm_next;
                srow[32*sp[2:0] +: 32] <= sm_lane;
                if (sp[2:0] == `P-1) fsm <= S_SW;
                sp <= sp + 8'd1;
            end
            S_SW: begin                       // commit the finished lane word
                lst_we <= 1'b1;
                lst_wa <= sp[6:3] - 4'd1;
                lst_wd <= srow;
                if (sp[6:3] == `K) begin fsm <= S_ID; kcls <= 4'd0; lst_ra <= 4'd0; end
                else fsm <= S_SEED;
            end
            // ---- one draw per node fixes the initial state: c[v] = draw >> 29
            S_ID: fsm <= S_IDW;              // lst_q fills this cycle
            S_IDW: begin
                for (i = 0; i < `P; i = i + 1) begin
                    state_q[nid_w[i][5:0]] <= lnext[i][31:29];
                    lst_wd[32*i +: 32]     <= lnext[i];
                end
                lst_we <= 1'b1;
                lst_wa <= kcls;
                lst_ra <= (kcls == `K-1) ? 4'd0 : kcls + 4'd1;
                if (kcls == `K-1) begin kcls <= 4'd0; edge_addr <= 16'd0; fsm <= S_CLS; end
                else begin kcls <= kcls + 4'd1; fsm <= S_ID; end
            end
            // ---- one colour class
            S_CLS: begin
                // lst_q is valid here, so the draw, the direction and the
                // proposal are all known BEFORE the first edge word arrives.
                // That is what retires the dual accumulator: the old shared
                // multiplier delivered this four cycles late, and the fabric
                // had to speculate on both directions to fill the gap.
                // The draw is NOT latched here: lst_q only becomes valid at
                // the end of this cycle, so the proposal is taken one cycle
                // later, in S_RUN. Latching it here read the previous class's
                // lane states and produced a fabric that ran at the target
                // speed and computed the wrong answer -- which is exactly the
                // failure mode bit-exactness exists to catch.
                for (i = 0; i < `P; i = i + 1) begin
                    nid[i]  <= nid_w[i];
                    cur[i]  <= state_q[nid_w[i][5:0]];
                    dacc[i] <= 16'sd0;
                end
                ec <= 5'd0; ev1 <= 1'b0; ev2 <= 1'b0;
                fsm <= S_RUN;
            end
            S_RUN: begin
                // WGRP slots for every lane arrive together, so the fetch is
                // SLOTS/WGRP cycles instead of SLOTS. The blocks that pay for
                // the width are the ones threshold acceptance freed.
                if (ec == 5'd0)
                    for (i = 0; i < `P; i = i + 1) begin
                        lnew[i] <= lnext[i];
                        d1[i]   <= lnext[i][31];
                        prop[i] <= lnext[i][31] ? (cur[i] + 3'd7) : (cur[i] + 3'd1);
                    end
                if (ec + 5'd1 < GRPC) edge_addr <= (kcls * GRPC) + ec + 16'd1;
                ev1 <= (ec < GRPC);
                ev2 <= ev1;
                if (ev2)
                    for (i = 0; i < `P; i = i + 1) dacc[i] <= dacc[i] + csum[i];
                if (ec < 5'd31) ec <= ec + 5'd1;
                if (run_done) fsm <= S_COM;
            end
            S_COM: begin
                for (i = 0; i < `P; i = i + 1)
                    state_q[nid[i][5:0]] <= (dacc[i] <= cut_s) ? prop[i] : cur[i];
                lst_we <= 1'b1;                    // retire the advanced states
                lst_wa <= kcls;
                for (i = 0; i < `P; i = i + 1) lst_wd[32*i +: 32] <= lnew[i];
                // NXT is folded in here: it only advanced a counter and issued
                // the next class's two addresses, and once the fetch is short
                // a whole cycle spent on that is 11% of the class step.
                lst_ra    <= (kcls == `K-1) ? 4'd0 : kcls + 4'd1;
                edge_addr <= ((kcls == `K-1) ? 16'd0 : (kcls + 4'd1)) * GRPC;
                if (kcls == `K-1) begin
                    kcls <= 4'd0;
                    if (sweep_count == `SWEEPS-1) begin
                        if (restart_en) fsm <= S_EVAL;
                        else begin done <= 1'b1; fsm <= S_HALT; end
                    end else begin
                        sweep_count <= sweep_count + 16'd1;
                        fsm <= S_CLS;
                    end
                end else begin
                    kcls <= kcls + 4'd1;
                    fsm  <= S_CLS;
                end
            end
            S_EVAL: begin
                runs <= runs + 32'd1;
                if (solved_w) solves <= solves + 32'd1;
                if (run_idx < 32'd32) solve_vec[run_idx[4:0]] <= solved_w;
                run_idx  <= run_idx + 32'd1;
                cur_seed <= cur_seed + 64'd1;
                sm       <= cur_seed + 64'd1;
                sp <= 8'd0; kcls <= 4'd0; sweep_count <= 16'd0; cycles <= 32'd0;
                if (`RUNLIMIT != 0 && (runs + 32'd1) == `RUNLIMIT) begin
                    done <= 1'b1;
                    fsm  <= S_HALT;
                end else fsm <= S_SEED;
            end
            S_HALT: ;
            default: fsm <= S_HALT;
            endcase
        end
    end
endmodule
