# Native C++ Backend Benchmark

The pairwise projection kernel was moved from the Python research harness to a
C++17 shared library using contiguous arrays and an allocation-free hot loop.
Both backends execute the same mean-field equality-penalty algebra.

| task       |   variables |   local_states |   pairwise_edges |   rounds |   restarts |   python_seconds |   native_seconds |   measured_speedup |   python_quality |   native_quality |   python_energy |   native_energy |   native_best_round |
|:-----------|------------:|---------------:|-----------------:|---------:|-----------:|-----------------:|-----------------:|-------------------:|-----------------:|-----------------:|----------------:|----------------:|--------------------:|
| coloring   |         300 |              3 |              812 |      260 |          8 |         2.87161  |       0.0194465  |            147.667 |          0       |          0       |         0       |         0       |                  96 |
| MaxCut     |         800 |              2 |             3162 |      220 |          6 |         6.79111  |       0.030645   |            221.606 |       2408.22    |       2410.89    |       760.854   |       758.184   |                  87 |
| assignment |           8 |              8 |               28 |      320 |         10 |         0.311321 |       0.00248143 |            125.46  |          1.40981 |          1.25314 |         1.40981 |         1.25314 |                  33 |

The measured ratio is specific to this CPU/container and is not a general
hardware claim. Further native work can add thread-local OpenMP accumulation,
SIMD-specialized q=2/3/6 kernels and a CUDA edge kernel.
