// ============================================================================
// xorshift64* -- bit-exact twin of the C++ reference Rng (nspc_multicluster)
// ============================================================================
// state ^= state >> 12; state ^= state << 25; state ^= state >> 27;
// out    = state * 2685821657736338717  (0x2545F4914F6CDD1D), low 64 bits.
//
// The 64x64 constant multiply is heavy for a Cyclone IV at speed; version A
// is a correctness engine, so it runs combinationally at a low clock. Version
// B may swap in a cheaper generator -- deliberately, recorded, breaking bit
// equivalence only after equivalence has served its purpose.
// ============================================================================
module cs_rng64 (
    input  wire        clk,
    input  wire        rst,        // synchronous, loads seed
    input  wire [63:0] seed,
    input  wire        step,       // advance one draw
    output wire [63:0] draw        // the value the C++ next() would return
);
    reg [63:0] state;

    wire [63:0] s1 = state ^ (state >> 12);
    wire [63:0] s2 = s1 ^ (s1 << 25);
    wire [63:0] s3 = s2 ^ (s2 >> 27);

    assign draw = s3 * 64'h2545F4914F6CDD1D;

    always @(posedge clk) begin
        if (rst)       state <= (seed == 64'd0) ? 64'h9E3779B97F4A7C15 : seed;
        else if (step) state <= s3;
    end
endmodule
