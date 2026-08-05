# Hardware Directions

The mathematics is carrier-agnostic. Candidate physical carriers include:

- multiaxial nanomagnets and spintronic elements;
- ferroelectric or multiferroic domains;
- coupled phase oscillators;
- optical resonators with several readout axes;
- mechanical metamaterial cells;
- memristive crossbars with constrained internal state;
- room-temperature molecular or defect-center systems where several stable observables can be coupled.

A useful device must supply:

1. a compact internal state manifold;
2. several simultaneously accessible projections;
3. programmable local coupling;
4. bounded settling time;
5. nonvolatile or latched output when desired;
6. deterministic reset;
7. tolerable cross-talk and thermal noise;
8. readout that does not erase the architectural advantage.

The decisive engineering metric is not port count alone. It is

\[
\frac{\text{useful parallel relations}}{\text{area}\times\text{energy}\times\text{settling time}}.
\]

## First plausible prototype

A near-term prototype does not need quantum coherence. A practical path is:

- 3 or 4 stable internal states;
- 4–8 directional couplers;
- external FPGA/MCU configuration;
- room-temperature operation;
- optical or magnetic readout;
- a small constraint or associative-memory benchmark.

The first fabrication goal should test whether body-enforced correlation reduces explicit routing or correction logic enough to offset the cost of extra ports.


## Sensor-light architecture

Projection ports should not automatically be implemented as separately
sampled digital sensors. A more plausible layout is:

1. ports exchange fields or forces directly between neighbouring bodies;
2. one or more input/anchor bodies are clamped;
3. only requested output bodies are digitized;
4. sparse edge-residual or cycle-check sentinels monitor health;
5. a full state snapshot, when needed, is reconstructed from one anchor and
   the programmed relative maps.

For a body with three independent ternary coordinates, noiseless full-state
readout needs three independent ternary observations. The other projections
can remain analog/physical and still provide fan-out, coupling and local
redundancy. This removes the unrealistic assumption of `13 ADCs × N bodies`.

The readout metric should therefore distinguish:

\[
\text{physical coupling ports}\neq\text{externally digitized channels}.
\]

A prototype can have many passive or direct-coupled surfaces but only a few
instrumented anchors, outputs and diagnostics.
