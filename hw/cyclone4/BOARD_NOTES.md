# The board, measured

The dev board is an **EP4CE6E22C8N core board** ("MAFS-A5 / FPGA CORE BOARD,
Intel Cyclone 4"), and **none of its pin map was documented anywhere we could
find**. Published pinouts for superficially identical EP4CE6 boards are wrong
for this one. Every number below was determined experimentally, on the board,
and each entry states how — so that a future session never repeats the search.

## The map

| what | value | how it was found |
|---|---|---|
| device | EP4CE6E22C8N | JTAG IDCODE `0x020F10DD` (shared by EP3C5/EP3C10/EP4CE6/EP4CE10) |
| **clock** | **PIN_91** (CLK4), **25 MHz** | blink-count self-report: seven candidate clock inputs each drove the LEDs with its own blink count; the board blinked **7** ⇒ PIN_91 |
| **UART TX** (FPGA → CH340) | **PIN_33** | every output pin transmitted its own index as a UART byte; the host received `0x2a` = index 9 ⇒ PIN_33 |
| UART baud | 115200-8N1 needs divisor **217** | a divisor of 434 decoded cleanly at 57600, so f = 57600 × 434 = 25.0 MHz |
| input-only pins | 23, 24, 25, 88, 89, 90, 91 | fitter error 169009: "cannot place output in input pin location" — these are CLK0–CLK7 |
| host serial | `/dev/ttyUSB0`, CH340 `1a86:7523` | present on the same USB cable as power |
| JTAG | USB-Blaster clone `09fb:6001` | works with openFPGALoader; **not** with Quartus `jtagd` ("USB-Blaster variant … unable to lock chain") |

## The two traps that cost the most time

**1. SRAM configuration does not stick — you must write the flash.**
`openFPGALoader -m file.rbf` reports `Load SRAM 100% … Done`, and it is telling
the truth, but the FPGA immediately reconfigures from its SPI flash and the
factory demo returns. Every JTAG-loaded design appeared to do nothing. The
symptom that gave it away was human: the factory LED-bar animation was
*unchanged* after dozens of programming attempts, and stopped only when the
flash itself was written.

    # this is the only form that takes effect on this board
    openFPGALoader -c usb-blaster --fpga-part ep4ce622 -f -r design.rbf

The bridge bitstreams must be installed where openFPGALoader looks for them:

    sudo mkdir -p /usr/local/share/openFPGALoader
    sudo cp <ofl-src>/spiOverJtag/* /usr/local/share/openFPGALoader/

**2. A UART line held low is not a stream of zeros.**
Driving TX low produces exactly **one** `0x00` (a BREAK), not a continuous
stream. An early "clock detector" relied on the opposite assumption and
declared every clock pin dead — including the one that works. Any pin probe on
this board must look for *transitions*, never for a level.

A third, smaller trap: routing a 50 MHz clock straight to the TX pin produces
**no** bytes at all (far too fast for the receiver to frame), so "0 bytes" from
that test means nothing either way.

## Toolchain, on the Linux host

- Quartus Prime Lite 23.1std.1 installs from
  `QuartusLiteSetup-23.1std.1.993-linux.run`; the Cyclone device package
  (`cyclone-23.1std.1.993.qdz`) is **a plain zip** — when `--qinstall` and
  `dev_install.run` both fail silently, unzip it and merge `quartus/` into the
  install tree by hand. That is what finally provided `cycloneive`.
- `openFPGALoader` from Ubuntu's repository is too old to know
  `0x020F10DD`; build from source (the current tree lists
  `EP3C5/EP3C10/EP4CE6/EP4CE10` and ships `spiOverJtag_ep4ce622.rbf.gz`).
- Programming needs only a udev rule, never a signed driver:
  `SUBSYSTEM=="usb", ATTR{idVendor}=="09fb", ATTR{idProduct}=="6001", MODE="0666"`.

## Working project settings

```tcl
set_global_assignment -name FAMILY "Cyclone IV E"
set_global_assignment -name DEVICE EP4CE6E22C8
set_global_assignment -name RESERVE_ALL_UNUSED_PINS "AS INPUT TRI-STATED"
set_location_assignment PIN_91 -to clk        ;# 25 MHz
set_location_assignment PIN_33 -to uart_tx    ;# 115200, divisor 217
```

## The memory-timing fix (and what it did not fix)

Timing analysis cleared the suspect everyone reaches for first: at 25 MHz the
design closes with **19.7 ns of setup slack**, so the 64x64 PRNG multiply is
not the problem. The real difference between simulation and silicon was
memory latency, and the engine now handles it explicitly -- `state_q` and
`csr_row` forced into logic so their reads really are combinational, `csr_ent`
and `rom` left in M9K and read through registers with a wait state each.
Bit-for-bit equivalence against the C++ reference **still passes** after the
rewrite (0 of 64 mismatches), and the design fits in 21% of the logic and 34%
of the memory with 12.7 ns of slack.

That fix was necessary and is not sufficient: the board still does not report.
The remaining symptom is not a logic bug but an instrumentation one -- the
same bitstream, reloaded, decodes as `0x2a` on one run and `0x08` on another,
and a fine baud sweep finds a clean single-byte lock at 115200 that does not
correspond to any byte the design should send. Something about the board's
clock or the CH340 link is not reproducible between loads, and that has to be
settled with an oscilloscope or a second serial adapter rather than by
guessing from the far end of an SSH session.

## Status

Designs that run on this board, confirmed: counters driving every output pin
(the LED blink-count test) and continuously-rotating UART shift registers (the
pin-identification test, whose byte arrived cleanly on the host).

The full engine does **not** yet run on the board, and the two suspects are
recorded in `FPGA_PLAN.md`: M9K memories read synchronously in hardware where
the simulation read them combinationally, and the 64×64 multiply in the
xorshift PRNG sitting on the critical path. Both are timing differences
between simulation and silicon — which is exactly the class of problem
version A exists to expose.
