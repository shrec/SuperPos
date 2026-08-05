# Roadmap

## Phase 1 — Mathematical validation

- Add exact finite-field and coding-theory proofs.
- Compare against optimized Potts, belief-propagation and LDPC implementations.
- Test correlated rather than independent channel noise.
- Measure convergence versus graph diameter, degree and spectral gap.
- Search non-linear projection bodies that are not simple linear codes.
- Derive minimal sensor placement for non-bijective and partially observed networks.
- Optimize sparse cycle/edge diagnostics for coherent body faults.

## Phase 2 — Physical dynamics

- Replace abstract confusion matrices with field-level differential equations.
- Add finite propagation speed, attenuation, cross-talk and thermal noise.
- Model fan-out loading and sensor back-action.
- Add explicit energy, readout and reset accounting.

## Phase 3 — Material candidate

- Select one carrier: magnetic, ferroelectric, oscillator, optical or mechanical.
- Fit model parameters from published or measured device data.
- Build a 4–32 body prototype.
- Benchmark one narrow task against a digital baseline.

## Phase 4 — Architecture

- Define programming/configuration interface.
- Map constraints and learned representations onto body ports.
- Explore hybrid CPU/GPU/FPGA control.
- Build reproducible hardware evidence and independent review package.


## Binary cube hardware path

- identify a material primitive whose opposite surfaces produce complementary
  binary responses;
- determine whether edge and corner interactions arise physically or require
  extra transducers;
- compare embodied 26-feature coupling against explicit CMOS minterm logic;
- measure whether rotation/routing can be changed more cheaply than digital
  rewiring;
- test structured face-region loss, cross-talk and common-mode body flips.
