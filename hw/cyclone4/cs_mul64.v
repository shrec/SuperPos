// ============================================================================
// cs_mul64 -- pipelined 64x64 -> low 64 bits, one result per cycle, tagged
// ============================================================================
// The single expensive resource in the fabric, and the reason version A ran at
// a quarter of the oscillator: combinationally, this multiply misses setup by
// 10.7 ns on an EP4CE6. Here it is cut into three registered stages and shared
// by every lane, so the parallel fabric can be BOTH wider and faster than the
// sequential engine it replaces.
//
// Decomposition into 16-bit chunks, keeping only what survives truncation to
// 64 bits: the products that land at or above bit 64 are never formed, and the
// group shifted left by 48 is computed 16 bits wide because nothing else of it
// survives. Ten 16x16 products, which Quartus maps to embedded multipliers.
//
// Generic in both operands on purpose: xorshift64* multiplies by one constant,
// splitmix64 (the per-lane seeding sequencer) by two others, and one shared
// unit serves all three rather than three constant multipliers competing for
// the same DSP blocks.
//
// Latency 3 cycles from the edge that captures in_valid; the tag returns with
// the product so the requester need not track issue order.
// ============================================================================
// Stated explicitly because the parent asks for logic multipliers and that
// request propagates down the hierarchy: without this the ten 16x16 products
// land in LEs and the design grows to 121% of the part.
(* multstyle = "dsp" *)
module cs_mul64 (
    input  wire        clk,
    input  wire        in_valid,
    input  wire [3:0]  in_tag,
    input  wire [63:0] a,
    input  wire [63:0] b,
    output reg         out_valid,
    output reg  [3:0]  out_tag,
    output reg  [63:0] p
);
    wire [15:0] a0 = a[15:0],  a1 = a[31:16], a2 = a[47:32], a3 = a[63:48];
    wire [15:0] b0 = b[15:0],  b1 = b[31:16], b2 = b[47:32], b3 = b[63:48];

    // stage 1: the partial products
    reg [31:0] p00, p01, p10, p02, p11, p20;
    reg [15:0] p03, p12, p21, p30;          // only their low 16 bits survive <<48
    reg        v1;
    reg [3:0]  t1;
    always @(posedge clk) begin
        p00 <= a0 * b0;
        p01 <= a0 * b1;  p10 <= a1 * b0;
        p02 <= a0 * b2;  p11 <= a1 * b1;  p20 <= a2 * b0;
        p03 <= a0 * b3;  p12 <= a1 * b2;  p21 <= a2 * b1;  p30 <= a3 * b0;
        v1  <= in_valid;
        t1  <= in_tag;
    end

    // stage 2: two partial sums, so no single adder carries seven terms
    reg [63:0] s_a, s_b;
    reg        v2;
    reg [3:0]  t2;
    always @(posedge clk) begin
        s_a <= {32'd0, p00} + {16'd0, p01, 16'd0} + {16'd0, p10, 16'd0};
        s_b <= {p02, 32'd0} + {p11, 32'd0} + {p20, 32'd0}
             + {(p03 + p12 + p21 + p30), 48'd0};
        v2  <= v1;
        t2  <= t1;
    end

    // stage 3: the product
    always @(posedge clk) begin
        p         <= s_a + s_b;
        out_valid <= v2;
        out_tag   <= t2;
    end
endmodule
