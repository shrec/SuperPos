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
| **clock** | **PIN_91** (CLK4), **50 MHz** | pin found by blink-count self-report (the board blinked **7**); frequency fixed by the verified configuration below |
| **UART TX** (FPGA → CH340) | **PIN_11** | every output pin transmitted a framed text message naming itself; the host received `P0b` ⇒ PIN_11 |
| verified UART setup | engine on osc/4 = 12.5 MHz, divisor **217**, host **57600** | the configuration that produced a byte-exact match against the C++ reference |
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

**2. Gapless UART frames give confident, wrong answers.**
Three separate conclusions were drawn from a transmitter that sent frames
back to back with no idle time, and all three were wrong: the TX pin
(`PIN_33`, actually `PIN_11`), the clock rate (25 MHz, actually 50), and once
"every clock pin is dead". A continuous bit stream lets the receiver lock onto
*any* bit boundary and onto aliased baud rates, so it returns a stable,
repeatable, plausible byte that is a rotation of the truth. The cure is to
give the frame its own delimiters: a message like `P<hh>
` is either
readable or obvious garbage, and cannot quietly mislead.

**3. A UART line held low is not a stream of zeros.**
Driving TX low produces exactly **one** `0x00` (a BREAK), not a continuous
stream. An early "clock detector" relied on the opposite assumption and
declared every clock pin dead — including the one that works. Any pin probe on
this board must look for *transitions*, never for a level.

A further trap: routing a 50 MHz clock straight to the TX pin produces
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

## Working project settings (the verified configuration)

```tcl
set_global_assignment -name FAMILY "Cyclone IV E"
set_global_assignment -name DEVICE EP4CE6E22C8
set_global_assignment -name RESERVE_ALL_UNUSED_PINS "AS INPUT TRI-STATED"
set_location_assignment PIN_91 -to clk100     ;# 50 MHz oscillator
set_location_assignment PIN_11 -to uart_tx    ;# divisor 217, host reads 57600
```

Version A runs on a divide-by-4 of the oscillator (12.5 MHz). At the full rate
its 64x64 PRNG multiply misses setup by 10.7 ns; divided, it closes with
**9.0 ns** of slack.

**Version B runs at the full 50 MHz** (`cs_fabric_top.v`, UART divisor 433,
host reads 115200) because the same multiply is cut into three registered
stages and shared across the lanes: +3.349 ns of setup slack at the 85 C
corner. The two designs therefore differ in clock rate as well as in width,
and experiment 60 reports the two factors separately.

    set_location_assignment PIN_91 -to clk50      ;# 50 MHz oscillator
    set_location_assignment PIN_11 -to uart_tx    ;# divisor 433, host 115200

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

## Status: the engine runs, and its output is byte-exact

    BOARD: NSPC 1fff D 4444444444444444555555555555555555555555666666665555555544444444
    GOLD:  NSPC 1fff D 4444444444444444555555555555555555555555666666665555555544444444
    EXACT MATCH: hardware == C++ reference

Reproduced three times, 37 identical frames in a single capture window. The
board reaches sweep 8191, asserts done, and reports all 64 node states
identically to the reference implementation.
