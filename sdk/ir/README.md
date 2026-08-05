# nspc IR

Versioned intermediate representation — the contract between all front-ends
and all backends (CPU, CUDA, future FPGA/analog device).

Scope of the spec:

- factor graph: q-state variables, factor kinds (pairwise equality/collision,
  higher-order), weights, topology;
- schedule: update policy, damping, temperature/mix schedules, stopping rules;
- readout: anchors, requested outputs, sentinel/consistency channels
  (sensor-light architecture from `docs/HARDWARE.md`);
- versioning and capability negotiation per backend.

Deliverable: `ir-spec.md` + JSON schema + conformance fixtures.
Design rule: nothing backend-specific leaks into the IR.
