# nspc-cuda

CUDA backend: edge-parallel accumulation and batched projection updates.

Open question to answer first (research chat record, question 7): is the
bottleneck compute or memory bandwidth on edge-parallel layouts?
Deliverable: kernel set + same conformance fixtures as nspc-cpu +
quality-time curves against the CPU backend at equal wall-clock.
