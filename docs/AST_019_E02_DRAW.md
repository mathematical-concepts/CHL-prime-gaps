# AST-019 · E02 prospective draw and definitive coordinates

**W19 · [114000000000, 114500000000) · Selection final · E02 execution pending separate authorization**

This record supplies the binding values of L and U for [protocol revision 2](AST_019_E02_PROTOCOL.md), sections 1 and 2. All statistical decisions and seeds remain frozen. No evaluation observations were accessed, no primes were generated and no fit or score was computed.

## 1 · Pre-acquisition verification

The investigator authorized the draw in “AST-019 — E02 — AUTORIZACIÓN DEL SORTEO PROSPECTIVO”, sections 2–6. The operator verified freeze commit `b9665541be5b041ad174cd3131a7eb7fb9a4fcc0` on HEAD and local main. The three selection documents matched the supplied Git IDs in the commit, the working index and the checked-out files. No local change affected the procedure.

| Frozen input | Git blob |
|---|---|
| [Window manifest, section 4, algorithm 1.0.0](AST_019_E02_WINDOWS.md) | `e8b3b6911fc7dc4b292ec52df218836244d34f8e` |
| [Protocol, revision 2](AST_019_E02_PROTOCOL.md) | `022a4dad4943888e1ce64c8b58a9358e03c9188b` |
| [Provenance](AST_019_E02_PROVENANCE.md) | `6479f50e3624589303eb477a48ade3b8559b2e4c` |
| [E01b support certificate](AST_019_E01b_CERTIFICATES.md) | `62b88cf9d5c3a43ad1ad73ed75602b9c03b6da05` |

All 20 rows matched the regular partition. Rule X1 removes W09 and W10 in full because their overlaps with the retired proposal span 200,000,000 and 300,000,000 integers respectively. The verified zero-based vector was `W01 W02 W03 W04 W05 W06 W07 W08 W11 W12 W13 W14 W15 W16 W17 W18 W19 W20`.

## 2 · Acquisition and decision

Codex obtained the first fresh 32 bytes from the Windows operating system through Python 3.12.14 `secrets.token_bytes(32)`. The [ordered transcript](AST_019_E02_DRAW.jsonl) was created exclusively for this draw. The operator wrote the complete hexadecimal block, flushed the stream and called `os.fsync` before decoding the bytes. The timestamp comes from the system UTC clock immediately after acquisition. The transcript stores u and T as decimal strings to preserve integer precision.

| Field | Recorded value |
|---|---|
| Block ordinal | 1 |
| UTC | `2026-12-20T00:32:38.179185Z` |
| Seed, 64 hexadecimal digits | `60197014007d17b6e38329fe0296b43026153b207ad537ea3432d4dbbbf9e5e8` |
| Unsigned big-endian u | `43466978175454266903238098710566122341020700979185875642284639910484703307240` |
| N | 18 |
| T = 2^256 − (2^256 mod 18) | `115792089237316195423570985008687907853269984665640564039457584007913129639920` |
| Decision | u < T, accepted on the first input, zero rejections |
| Eligible index, u mod 18 | 16 |
| Window | W19 |
| L inclusive | 114000000000 |
| U exclusive | 114500000000 |

## 3 · Independent replay

**Passed.** A separate JavaScript V8 BigInt calculation read the saved transcript only. It checked the single input and decision, then accumulated the 32 hexadecimal byte pairs from left to right with `u = 256*u + byte`. It computed `T = floor(2^256 / 18) * 18` by integer division and recovered `i = u - 18*floor(u / 18)` after checking acceptance. Skipping the two excluded windows gives one-based window number `i + 1` for i below 8 and `i + 3` otherwise. Starting at 105000000000 with stride 500000000 independently recovers both bounds. The unsigned integer, threshold, decision, index 16, W19 and [114000000000, 114500000000) all matched. No further random input was requested.

## 4 · Definitive partition

Each row denotes a half-open interval of 10,000,000 integers. The 50 rows partition the selected 500,000,000 positions without gaps or overlaps.

| b | Lower inclusive | Upper exclusive |
|---:|---:|---:|
| 0 | 114000000000 | 114010000000 |
| 1 | 114010000000 | 114020000000 |
| 2 | 114020000000 | 114030000000 |
| 3 | 114030000000 | 114040000000 |
| 4 | 114040000000 | 114050000000 |
| 5 | 114050000000 | 114060000000 |
| 6 | 114060000000 | 114070000000 |
| 7 | 114070000000 | 114080000000 |
| 8 | 114080000000 | 114090000000 |
| 9 | 114090000000 | 114100000000 |
| 10 | 114100000000 | 114110000000 |
| 11 | 114110000000 | 114120000000 |
| 12 | 114120000000 | 114130000000 |
| 13 | 114130000000 | 114140000000 |
| 14 | 114140000000 | 114150000000 |
| 15 | 114150000000 | 114160000000 |
| 16 | 114160000000 | 114170000000 |
| 17 | 114170000000 | 114180000000 |
| 18 | 114180000000 | 114190000000 |
| 19 | 114190000000 | 114200000000 |
| 20 | 114200000000 | 114210000000 |
| 21 | 114210000000 | 114220000000 |
| 22 | 114220000000 | 114230000000 |
| 23 | 114230000000 | 114240000000 |
| 24 | 114240000000 | 114250000000 |
| 25 | 114250000000 | 114260000000 |
| 26 | 114260000000 | 114270000000 |
| 27 | 114270000000 | 114280000000 |
| 28 | 114280000000 | 114290000000 |
| 29 | 114290000000 | 114300000000 |
| 30 | 114300000000 | 114310000000 |
| 31 | 114310000000 | 114320000000 |
| 32 | 114320000000 | 114330000000 |
| 33 | 114330000000 | 114340000000 |
| 34 | 114340000000 | 114350000000 |
| 35 | 114350000000 | 114360000000 |
| 36 | 114360000000 | 114370000000 |
| 37 | 114370000000 | 114380000000 |
| 38 | 114380000000 | 114390000000 |
| 39 | 114390000000 | 114400000000 |
| 40 | 114400000000 | 114410000000 |
| 41 | 114410000000 | 114420000000 |
| 42 | 114420000000 | 114430000000 |
| 43 | 114430000000 | 114440000000 |
| 44 | 114440000000 | 114450000000 |
| 45 | 114450000000 | 114460000000 |
| 46 | 114460000000 | 114470000000 |
| 47 | 114470000000 | 114480000000 |
| 48 | 114480000000 | 114490000000 |
| 49 | 114490000000 | 114500000000 |

## 5 · Stopping point

The selection was prospective and independent of outcomes. The window is separate from known historical exposures. Undocumented prior experiments remain possible. If positive evidence of exposure emerges, stop for investigator review without a replacement draw. This selection closes the draw only. E02 requires express authorization.
