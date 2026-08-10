# Limitations

What is not established, stated at the same grade as what is. Every entry
names the experiment that would remove it; an entry with no such experiment
is a scope statement, not a to-do.

This file was for a long time an artifact of the projection era and did not
absorb experiments 40–61 — it did not mention the relational solver, the
cascade-only scope of nearly every law in `MATHEMATICS.md`, or the fact that
the hardware leg loses on time. That gap was found by audit, not by use,
which is the usual way a limitations file rots.

## 1. The hardware is exact and, as of exp 66, faster than one CPU core

The strongest hardware claim is an agreement-of-instruments claim, not a
performance claim: RTL == C++ == silicon, byte for byte, including *which*
of 400 restarts solve and every one of 26.6 million cycles (exps 57, 59, 60,
61). That survives any objection about instance choice.

The performance claim is negative. Measured end to end on identical work,
`A_hw = 0.310`: the EP4CE6E22C8N takes 532.28 ms where one i5-14400F core
takes 164.74 ms — **3.23× slower**. Version B is 19.8× faster than version A
on the same part, which closed the gap from 72.4× to 3.23×, and it is still
a loss.

The claim that once stood here - that an EP4CE6 cannot beat one core under any
architecture - was retracted by exp 65 and **disproved by exp 66**, which
measured `A_hw = 1.049` on the board: 148.17 ms against the core's 155.47 ms.
The remaining honest caveat is that parity is exceeded by 5%, which is inside
the range a different host could move, and that it holds for one instance on
one board. The original error: It rested on the edge fetch being
ten cycles, which assumed all ten slots are always read (threshold acceptance
decides at 7.52 on average) and that the fetch is one slot per cycle (true only
while the acceptance ROM occupied eleven memory blocks). The arithmetic now
puts a wide-fetch, overlapped design at ~7.5 cycles per class step and
`A_hw ~ 1.26`. Parity is reachable; it has not yet been measured on a board,
and until it is, `A_hw = 0.526` is the standing figure.

## 2. The binary baseline is single-spin-flip, and everything inherits it

The load-bearing comparison — 0/75 for binary against 75/75 for all three
relational variants on planted-barrier families (exp 42b) — is against
**single-spin-flip annealing**. No cluster-move (Swendsen–Wang, Houdayer),
no parallel tempering and no replica-exchange baseline exists anywhere in
the record.

Everything downstream inherits that: the volume-versus-boundary barrier
mechanism, the cutwidth invariant on the binary side, the cascade result,
the causal corrector, and the entire hardware line's reason to exist. If a
generic cluster-move solver crosses these barriers at equal wall clock, the
*law* survives — it remains true of single-flip binary — but the advantage
narrative does not. Removed by: queue item **Q-A**, which is for this reason
the highest-value open item in the repository.

## 3. Almost every law is measured on one instance family

From exp 45 onward the instance is the cascade: eight complete-8 clusters in
a ring, one field-anchored, n = 64. `CELL_SPEC.md` says so in its scope, and
`MATHEMATICS.md`'s measured facts inherit it. The (X, Y) collapse, the
minimal alphabet q\* = 6–8, the integer-cell parity, the corrector and all
four hardware experiments are cascade results. Removed by: queue item
**Q-I** — run the frozen cell on the geometric, triangle-frustrated and
irregular families, and at other q.

## 4. Several separations are small-n, and this project has been burned by that

Exp 52 reported a ~2σ integer-versus-float gap at 25 seeds that exp 53
dissolved at 200. That lesson was applied to the comparison that prompted
it and not retroactively: the exp-45 cascade separation (16/25 versus 0/25)
and the corrector's improvement (34/50 → 46/50) have not been re-run at
comparable seed counts. Removed by: re-running both at 200+ seeds, which is
cheap and unattended.

## 5. Numbers quoted from wide bands

The `A_hw ≈ 49.5×` prediction for a 64-lane synchronous fabric carries a
95% band of [22.9, 106.7] — a 4.7× span — and the point estimate is what
gets quoted downstream. The synchronous schedule's ×1.29 sweep penalty is
likewise a point estimate inside overlapping bands. Removed by: more seeds,
or by building the thing on a part that can hold 64 lanes.

## 6. Z's threshold is fitted, not derived

The causal variable separates flipped from stalled groups (0.401 versus
0.150) and predicts at 0.891 held out, but its critical constant was
calibrated, not derived. `z_crit` is deliberately a firmware-settable port
in the RTL for exactly this reason. Removed by: queue item **Q-H**, the
separatrix-crossing work calculation.

## 7. The fused-kernel advantage region is asserted at its edges

The 10.2× at `D = 3` is measured against cuBLAS-plus-quantize. For the
low-dimensional nearest-neighbour and hashing workloads named as the
advantage region, that is not the incumbent anyone deploys; no comparison
against FAISS, HNSW or a hand-written 3D kernel exists. Removed by: queue
item **Q-D**.

## 8. Energy is not established

The one axis on which a 95 mW part might beat the core it loses to on time.
The FPGA side has only a Quartus PowerPlay vectorless estimate; the CPU side
failed outright, giving 1.57 W and 12.56 W as the marginal power of two
identical repetitions under host contention. **No energy ratio is claimed.**
Removed by: queue item **Q-M** — a quiet host and a board-side meter.

## 9. Modelling scope, carried forward from the projection era

- "Natural superposition" is a project term for simultaneous correlated
  projections. It must not be confused with coherent quantum superposition
  without additional evidence.
- The present `GF(3)` body is algebraic. No specific material is claimed to
  implement all 13 ports.
- Projection channels are not independent. Their correlation is the source
  of consistency and coding gain, but it also bounds information capacity.
- Several benchmarks use planted solutions and normalized noise.
- Ideal synchronous rounds do not include physical propagation, loading,
  routing, readout or reset time. **This applies to the projection-era
  results only** — the version-A and version-B engines are measured on real
  silicon with real clocks, and their reported times include everything.
- The recurrent affine benchmark combines probabilistic channel models
  rather than simulating individual field events at every edge and round.
- Comparisons before exp 39 are architectural baselines rather than
  state-of-the-art solver competitions. **From exp 39 onward this is no
  longer a valid disclaimer**: that harness is compiled, matched on measured
  wall clock, and reports failures — and it is the harness that retracted
  this project's own CPU claims. Item 2 above is the remaining baseline gap,
  and it must not shelter behind this line.

## CHSH separation boundary

The separated CHSH audit does not certify a fabricated physical qubit. It
shows that the current projection/phase and mode-correlated classical
carrier models are local hidden-variable models under independent separated
settings, so they remain bounded by $S \le 2$.

Rows that exceed $2$ either use a joint nonclassical amplitude state, which
is a simulation of qubit algebra, or explicit classical communication after
settings are chosen, which breaks the separated-measurement assumption. A
hardware upgrade must therefore supply a nonclassical carrier state under
separation; more classical projection ports, shared phase, or shared
randomness are insufficient.

The ceiling itself is a converging numerical settings search (1.73 → 1.99,
never passing 2), not a proof, except in the single-qubit case where it is
stated as a theorem.
