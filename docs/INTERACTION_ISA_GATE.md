# The interaction-ISA gate — what a new channel must survive

The research direction after the clock cell is not "richer physics". It is
a **minimal interaction algebra in which every added bit and connection has
measured computational value**. Physics (gravity, magnetism, optics,
inertia, waves) is a catalog of candidate interaction primitives —
distance-dependent coupling, orientation sensitivity, polarity, visibility,
inertia — never a simulation target.

This gate is binding on every proposed interaction channel, in the order
written. It exists because two cheap mistakes were already caught before
they happened: buying a channel with bits its alternative never got to
spend, and pricing a channel by solver-quality percent instead of by what
it costs the fabric.

## 1. The null hypothesis is equal-bit resolution

A channel that costs `b` state bits per node competes against the pure
phase cell with those same bits spent on resolution
(Definition 6.12: comparator `q' = q · 2^b`). "Mass improves the solver"
is not a result; the result is

    (q = 8) + b-bit channel   vs   q = 2^(3+b)

on the same instances, same seeds, same budget ladder, same TTS(p)
estimator. A channel that cannot beat plain resolution has no claim to its
bits, whatever it improves in isolation.

## 2. The price of a channel is a ledger, not a percent

Per Definition 6.12, a channel's cost has five entries, each reported
separately, none folded into another:

    C_state          extra state bits per node (and buffer bits if the
                     schedule needs them)
    C_LUT            interaction-table address bits it adds — separable
                     channels add table entries, joint channels multiply
                     them
    C_routing        wires/ports per node the fabric must add
    C_connectivity   edges it activates or deactivates on the working graph
    C_parallelism    the induced change in χ and class balance, hence in
                     lane slots per sweep (measured, not estimated:
                     `nspc_parallel_fabric --ceiling` on the modified graph)

The value ranking `V_c = ΔTTS_useful / C_c` orders candidates, but the
ledger is the record; a scalar exists to rank, never to hide a component.
A channel may be parallelism-POSITIVE (visibility gating deactivates
edges, raising the effective lane count) and that entry counts in its
favor with the same weight as any cost.

## 3. Separable is the default; joint interaction carries the burden

The default kernel is a sum of per-channel lookups,
`K = Σ_c K_c(Δ_c)` — additive LUT cost. A joint table `K(Δ_a, Δ_b)` —
multiplicative address cost — earns its place only by demonstrating a
**trajectory that no separable combination produces**: a collective
transition present with the cross-term and absent, at equal bits and equal
budget, without it. Numerical non-additivity of the kernel is not
evidence; solving something separable channels do not solve is.

## 4. Higher-order relations lift before they earn hardware

A relation among three or more bodies (A influences B through C:
reflection, mediation) is first encoded pairwise on a lifted graph —
virtual nodes and edges, the fabric unchanged. A native ternary-interaction
primitive is considered only when the lifted encoding measurably loses to
it on TTS × the full cost ledger. Lifting is the complexity firewall: the
fabric stays pairwise until a measurement, not an intuition, breaks it.

## 5. The pipeline, in order, with its artifacts

    software hypothesis      the channel, its bits, its intended mechanism,
                             written before any run
    equal-bit null           §1 comparison table
    new trajectory?          a transition class reachable with the channel,
                             unreachable without it (the q-crossover
                             discipline of exp 48)
    barrier reduction?       measured B with vs without, same instances
    TTS improvement?         TTS(p) per Definition 6.10, failures reported
    cost ledger              §2, all five entries
    RTL                      only for survivors, and only per
                             VERSION_B_PROTOCOL.md

A channel stops at the first stage it fails, and the failure is recorded
with the same care as a pass (`RESULTS.md`, as always).

## 6. The programmable MODE-unit waits for two survivors

A programmable geometric interaction unit (MODE_CLOCK, MODE_ATTRACT,
MODE_POLAR, …) is hardware for hypotheses until at least **two genuinely
distinct interaction modes have passed this gate independently**. One
survivor is a fixed-function cell; programmability is bought by the second
survivor, because only then does mode-switching have measured value.

## 7. Semantic axes obey the same gate

Mapping BitNN quantities onto geometry (confidence → inertia, semantic
distance → r, compatibility → polarity) changes the names, not the rules.
For semantic workloads the "new trajectory?" stage requires a task suite,
not a landscape family; everything else stands unchanged.
