# Theory

## 1. Relational state

Let `q` denote the complete physical state of a body and let `u` denote a sensor, neighbor, field direction, or interaction configuration. A measured response is

\[
r = M(q,u).
\]

A body therefore defines a response family

\[
\Sigma(q)=\{M(q,u):u\in U\}.
\]

This repository calls that family a **natural projection set**. The phrase is deliberately broader than the technical quantum-mechanical definition of superposition.

## 2. Important distinction

Many projections can be available simultaneously, but they are generally correlated because they derive from the same `q`. Therefore

\[
\text{many projections} \neq \text{many independent variables}.
\]

The possible advantage comes from enforcing useful correlations physically rather than calculating and storing every relation separately.

## 3. Minimal continuous element

A three-stable-state element can be modeled by

\[
V(x)=E_0x^2(x^2-1)^2,
\]

with minima at `-1`, `0`, and `+1`. Under an effective field `h`,

\[
U(x)=V(x)-hx,
\qquad
\tau\dot x=-\frac{\partial U}{\partial x}.
\]

This gives a compute-latch-reset primitive when the energy landscape is externally reconfigured.

## 4. GF(3) projection body

For an internal state

\[
z\in GF(3)^d,
\]

let every projective direction `a` expose

\[
p_a(z)=a^Tz\pmod 3.
\]

The number of unique nonzero directions is

\[
K=\frac{3^d-1}{2}.
\]

For `d=3`, `K=13`. The resulting code is the ternary simplex code `[13,3,9]`.

## 5. Network coupling

A general body network can be written

\[
E(q)=\sum_iV_i(q_i)-\sum_i b_i^TP_i(q_i)-\frac12\sum_{i,j}P_i(q_i)^TW_{ij}P_j(q_j).
\]

If the dynamics follow gradient descent and the couplings are symmetric,

\[
\Gamma_i\dot q_i=-\nabla_{q_i}E,
\]

then

\[
\frac{dE}{dt}\le 0.
\]

Directed or clocked variants need not have one global energy function but can realize low-depth propagation.

## 6. Affine recurrent model

The latest experiment assigns each edge an invertible affine relation

\[
z_j=M_{ij}z_i+t_{ij}\pmod 3.
\]

Each body maintains a distribution over 27 states. All bodies synchronously combine transported neighbor distributions, then apply damping and annealing. This is a model of physical recurrent consensus, not a claim that a real material already implements the exact update.

## One-anchor observability theorem

Let `G=(V,E)` be a connected body network. Each directed physical relation
stores a known bijection

\[
f_{uv}: S\rightarrow S,
\]

and the reverse relation stores its inverse. If every cycle is consistent,
then one complete anchor state determines the complete network.

Choose a root `r` and measure `s_r`. For any body `v`, choose a path
`r=v_0, v_1, ..., v_k=v` and compose the edge maps:

\[
s_v=(f_{v_{k-1}v_k}\circ\cdots\circ f_{v_0v_1})(s_r).
\]

Cycle consistency makes this value independent of the selected path. A
spanning tree is therefore sufficient for reconstruction. The non-tree edges
contain redundant consistency information rather than new state degrees of
freedom.

For a connected network of the 27-state `[13,3,9]_3` bodies, the globally
valid manifold has only 27 configurations once all relative maps are fixed:

\[
H_3(\text{whole network})=\log_3 27=3\text{ trits}.
\]

Thus the information-theoretic noiseless readout minimum is one complete body
state, not 13 projections per body. Projection ports may remain entirely in
the physical coupling domain.

For `C` disconnected components, the same argument gives `3C` independent
trits. The theorem does not apply unchanged to non-bijective constraints,
unknown couplings, inconsistent cycles, or general optimization systems in
which several relative configurations remain valid.

## Binary cube feature algebra

Let `x=(x,y,z)` be the three internal bits. Opposite faces expose each literal
and its complement. Every edge exposes one two-literal minterm, and every
corner exposes one three-literal minterm. The complete feature map is

`phi(x) = [6 face literals, 12 edge minterms, 8 corner minterms]`.

Only three coordinates are independent; the remaining 23 port values are
deterministic functions of those bits. The eight codewords have constant
weight seven and minimum Hamming distance eight. This is a nonlinear embodied
code, not 26 independent stored bits.

Because exactly one corner minterm is active for each input, any Boolean
function of three variables is an OR over a selected subset of the eight corner
ports. Proper cube rotation adds 24 orientation-preserving signed permutations
for spatial routing.

## Alternate ternary cube-lattice model

The repository also retains an algebraic `GF(3)^3` cube-lattice construction.
It treats the six signed face directions, twelve signed edge directions and
eight signed corner directions as 26 oriented linear projections of three
ternary coordinates. Antipodal directions reduce to the `[13,3,9]_3` simplex
code. This is a useful coding-theory model, but it is distinct from the
six-face die interpretation: the die study treats the labels `1..6` as six
simultaneous physical face outputs whose complete state is one of 24 cube
orientations.
