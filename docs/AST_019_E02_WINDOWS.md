# AST-019 · E02 prospective evaluation window manifest

Version **1.0.0** · 2026-12-20 · **Pre-draw freeze** · Seed unset · Window unset · Evaluation blocked

This manifest fixes the population, exclusions, order, acquisition rule and mapping for a single future draw. No randomness is required to construct or verify this document. The investigator must authorize the draw after reviewing this freeze. E02 execution requires its own authorization.

## 1 · Binding inputs

| Item | Identifier |
|---|---|
| Accepted documentary review | Commit `91f96a2dcccc0e90cb43b8cd3ba7162583055d37`, original provenance blob `0a4e6f85c3542acdb8a22ec98d3b00758ff43956` |
| [Provenance with closure note](AST_019_E02_PROVENANCE.md) | Git blob `6479f50e3624589303eb477a48ade3b8559b2e4c` |
| Original protocol | Git blob `612a45cf5009948d505e58446d78f1e03d064451` |
| [Revised protocol](AST_019_E02_PROTOCOL.md) | Git blob `022a4dad4943888e1ce64c8b58a9358e03c9188b` |
| [E01b support certificate](AST_019_E01b_CERTIFICATES.md) | Git blob `62b88cf9d5c3a43ad1ad73ed75602b9c03b6da05` |
| Selection implementation | Version 1.0.0 in section 4 of this file, integer arithmetic and unsigned big-endian decoding |

The freeze identifier is the first Git commit adding this manifest together with protocol revision 2. Record that full commit ID and the manifest blob ID in the later draw record. Check the files against that commit before obtaining randomness. A mismatch blocks selection. Preserve this document unchanged and record the draw separately.

## 2 · Candidate population and definitive order

All coordinates are decimal integers. Bounds are half-open. W01 through W20 partition [105000000000, 115000000000) in increasing order. For one-based window number i, $L_i=105000000000+(i-1)500000000$ and $U_i=L_i+500000000$. Each window has exactly 50 blocks indexed $b=0,\ldots,49$ with bounds $[L_i+10000000b,L_i+10000000(b+1))$. They are disjoint and cover the whole window. Only coordinates, the accepted historical inventory and the retirement decision enter this table.

| ID | L inclusive | U exclusive | Status | Exclusion | Eligible index (zero-based) |
|---|---:|---:|---|---|---:|
| W01 | 105000000000 | 105500000000 | Eligible | — | 0 |
| W02 | 105500000000 | 106000000000 | Eligible | — | 1 |
| W03 | 106000000000 | 106500000000 | Eligible | — | 2 |
| W04 | 106500000000 | 107000000000 | Eligible | — | 3 |
| W05 | 107000000000 | 107500000000 | Eligible | — | 4 |
| W06 | 107500000000 | 108000000000 | Eligible | — | 5 |
| W07 | 108000000000 | 108500000000 | Eligible | — | 6 |
| W08 | 108500000000 | 109000000000 | Eligible | — | 7 |
| W09 | 109000000000 | 109500000000 | Excluded | X1 | — |
| W10 | 109500000000 | 110000000000 | Excluded | X1 | — |
| W11 | 110000000000 | 110500000000 | Eligible | — | 8 |
| W12 | 110500000000 | 111000000000 | Eligible | — | 9 |
| W13 | 111000000000 | 111500000000 | Eligible | — | 10 |
| W14 | 111500000000 | 112000000000 | Eligible | — | 11 |
| W15 | 112000000000 | 112500000000 | Eligible | — | 12 |
| W16 | 112500000000 | 113000000000 | Eligible | — | 13 |
| W17 | 113000000000 | 113500000000 | Eligible | — | 14 |
| W18 | 113500000000 | 114000000000 | Eligible | — | 15 |
| W19 | 114000000000 | 114500000000 | Eligible | — | 16 |
| W20 | 114500000000 | 115000000000 | Eligible | — | 17 |

**Ordered vector E, with no gaps in the index.** Use this order directly. Do not sort again, shuffle, weight, or replace a window by its unexcluded portion.

~~~text
W01 W02 W03 W04 W05 W06 W07 W08 W11 W12 W13 W14 W15 W16 W17 W18 W19 W20
~~~

There are 20 initial windows, 2 excluded and 18 eligible. Every eligible window spans 500,000,000 integers. There are 9,000,000,000 eligible integer positions. The sampling unit is one complete window.

## 3 · Exclusion inventory

A half-open range $[a,b)$ overlaps $[L,U)$ exactly when $\max(a,L)<\min(b,U)$. Convert a historical inclusive upper endpoint to an exclusive upper endpoint by adding one. A shared boundary alone is not overlap. Reject the entire candidate on any positive overlap.

| Rule or reviewed evidence | Bounds or classification | Impact |
|---|---|---|
| X1 · Retired E02 proposal | [109300000000, 109800000000) | W09 intersects on [109300000000, 109500000000), 200,000,000 integers. W10 intersects on [109500000000, 109800000000), 300,000,000 integers. Exclude both in full. |
| Recorded DS1 training | [100000000000, 102000000000] inclusive | Below the candidate region |
| Historical CHL caches including margins | [99999000000, 102001000000] inclusive | Below the candidate region |
| Earlier pilot generation including margins | [99995000000, 100100010000] inclusive | Below the candidate region |
| Earlier DS1 generation including margins | [99990000000, 102000010000] inclusive | Below the candidate region |
| Recorded cumulative run | Upper bound 10000000000 | Below the candidate region |
| DS0, DS1 and DS2 planning alternatives | First two end at or below 102000000000. DS2 generation was planned from 999990000000. | Plans only, no additional exclusion |
| Larger candidate cumulative limits, including 200000000000 and above | Planning alternatives, no documented execution at those limits in the accepted review | No exclusion based on plans alone |
| Other positive evidence of exposure | None affecting the region in the closed inventory | No additional exclusion |

X1 is precautionary. No historical contamination of the retired interval was established. The review at the accepted revision is the evidence cutoff. The design is prospective, selected independently of results and separated from known historical intervals. Undocumented earlier experiments remain possible. Random selection cannot certify absence of prior exposure. If new positive exposure evidence emerges, stop for instructions without a substitute or automatic redraw.

## 4 · Uniform selection, version 1.0.0

**Acquisition is deferred.** After the Git freeze, the draw authorization must identify the provider before any seed is generated or disclosed. The default provider is the operator using a fresh independent operating-system random source. The investigator may instead designate themselves as provider before generation, using the same single-pass rule. Record the provider, source, UTC time and authorization reference. The provider must supply the first fresh 32 bytes from an independent uniform byte source, for example the operating system via Python `secrets.token_bytes(32)`. Preserve all leading zero bytes as exactly 64 hexadecimal digits. Never use a human-chosen value, a previously generated seed, an evaluated window, project statistics or a bootstrap stream. Do not retrieve, preview, test or choose among alternative seeds.

Record each input in order before mapping it. Use raw bytes directly, with no seeded PRNG, byte reversal, truncation or floating-point step. The selection stream is independent of the three statistical seeds 190840, 190841 and 190842. No bootstrap settings change.

**Reference implementation, specified only.** Input is a sequential stream of recorded 32-byte blocks. A malformed record, provenance failure or missing authorization stops the procedure. Only mathematical rejection at the specified cutoff permits the next block from the same source. If that block is unavailable, pause with the transcript intact.

~~~text
N = length(E)                         # exactly 18
T = 2^256 - (2^256 mod N)             # ^ denotes exponentiation
repeat:
    B = next recorded 32-byte block
    u = sum(B[j] * 256^(31-j) for j = 0,...,31)
    if u >= T:
        record rejection and continue
    index = u mod N
    select E[index] and its full [L,U) from section 2
    stop permanently
~~~

**Uniformity.** Since $2^{256}\bmod18=16$, precisely the highest 16 unsigned values are rejected. The accepted range contains a whole number of groups of 18 consecutive integers. Every residue occurs exactly $T/18$ times. Independent continuation after rejection therefore gives each eligible window probability $1/18$ and each excluded window probability zero. The first accepted block is binding. Replaying a transcript uses the recorded blocks only.

## 5 · Later draw record and stopping point

After draw authorization, preserve the freeze commit and file IDs, selection version, provider and acquisition record, every ordered hexadecimal block, rejection decisions, accepted unsigned integer, zero-based eligible index, window ID, L, U and all 50 block bounds. Verify replay from the same transcript before any further action. A disagreement requires a stop. Neither an unfavorable coordinate nor any later observation permits a replacement.

Only L and U in the [protocol](AST_019_E02_PROTOCOL.md) can be supplied by this procedure. DS1, training-only fits, $Y=47$, $x=10^{11}$, $S\le40$, the 190-cell mask, P1/P2, statistical seeds, exclusions, outside-mass policy, uncertainty, budgets and stopping rules remain fixed. No seed, draw, candidate observations, parameter fitting or evaluation are authorized by this freeze.
