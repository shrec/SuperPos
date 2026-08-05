# Limitations

- "Natural superposition" is a project term for simultaneous correlated projections. It must not be confused with coherent quantum superposition without additional evidence.
- The present `GF(3)` body is algebraic. No specific material is claimed to implement all 13 ports.
- Projection channels are not independent. Their correlation is the source of consistency and coding gain, but it also bounds information capacity.
- Several benchmarks use planted solutions and normalized noise.
- Ideal synchronous rounds do not include physical propagation, loading, routing, readout, or reset time.
- The recurrent affine benchmark combines probabilistic channel models rather than simulating individual field events at every edge and round.
- Comparisons are architectural baselines, not state-of-the-art solver competitions.

## CHSH separation boundary

The separated CHSH audit does not certify a fabricated physical qubit. It shows that the current projection/phase and mode-correlated classical carrier models are local hidden-variable models under independent separated settings, so they remain bounded by $S \le 2$.

Rows that exceed $2$ either use a joint nonclassical amplitude state, which is a simulation of qubit algebra, or explicit classical communication after settings are chosen, which breaks the separated-measurement assumption. A hardware upgrade must therefore supply a nonclassical carrier state under separation; more classical projection ports, shared phase, or shared randomness are insufficient.
