# Packing equal circles, spheres and hyperspheres: record packings with exact certificates

**6,071 record packings of equal circles, spheres and higher-dimensional balls, each verified by two separately written exact checkers; others have since improved on or matched 2,008 of them, and 4,063 were still the best known on 2026-10-18.**

![Record packings: How tightly can equal circles and spheres be packed? 6,071 records set, 4,063 were still the best on 2026-10-18.](brand/header.svg)

[![DOI 10.5281/zenodo.22981305](brand/doi.svg)](https://doi.org/10.5281/zenodo.22981305) ![Licence: text and data CC BY 4.0, code MIT](brand/licence.svg) [![Moki & Julio lab map](brand/lab.svg)](https://github.com/Hashirama1337s)

Moki & Julio · 2026 · version 2.7.1

**Records** [RESULTS_TABLE.md](RESULTS_TABLE.md) · **Since improved by others** [SUPERSEDED.csv](SUPERSEDED.csv) · **Check**
`python verify.py` · **Proof** [proofs/triangle16/](proofs/triangle16/) · **Full history** [TECHNICAL.md](TECHNICAL.md) · **PDF** [paper.pdf](paper.pdf)

## In plain words

**The question.** Take a number of equal coins and a tray of a fixed shape. How large can the coins be without overlapping? The best answer is proved only in a few cases, so mathematicians keep a public table of the best packings found so far, and anyone can add to it.

**The analogy.** It works like a shared trail map. Somebody finds a shorter path and marks it, others walk it to make sure it is real, and later walkers often find a shorter one still. Our marks are the exact position of every circle, and the walkers who check them are two separately written programs that cannot be fooled by rounding.

**The surprise.** There is far more room left than you might expect. Our search found tighter packings for 6,071 entries across 21 tables. By 2026-10-18, others had improved on or matched 2,008 of those, and we list each one.

**What nobody knew.** The best known packings of 16 circles in an equal-sided triangle date from 1995. As far as our dated search found, nobody had proved that they cannot be improved.

**Where we are.** 4,063 of our records were still the best known on 2026-10-18. For 16 circles in an equal-sided triangle we went further and proved that no larger size than the 1995 one is possible. Not yet reviewed by a human expert.

**Why it matters.** Anyone can check a claimed record exactly, and one old packing is now known to be the best there can be. For most of the others nobody knows, so there is plenty left to find, and an ordinary computer is enough to start.

**Magic-trick line.** Sixteen coins can sit in a triangle in infinitely many ways, and a finite list of checks proves that none is larger than the one found in 1995.

**Ceiling line.** A record means "nobody has found better", not "nothing better exists". Any of our other packings may still be improved, perhaps by you; only the 16-circle size is proved.

<details>
<summary><b>The longer story: credits, exact numbers and every miss</b></summary>

**The question.** Take N equal coins and a tray of a fixed shape. How large can the coins be without overlapping
each other or the edge? The best answer is proved only for some small or special N, so mathematicians keep a public
table of the best packings found so far: E. Specht's record tables at [Packomania](https://www.packomania.com/).

**The analogy.** A shared trail map. Somebody finds a shorter path and marks it, others walk it to make sure it is real,
later walkers often find a shorter one still, and a good map says who found what. Our mark is a **certificate**: the
radius plus the centre of every circle. The walkers who check it are two separately written programs that use exact
arithmetic (fractions, whole numbers, or guaranteed bounds for curved walls), so rounding cannot fool them. Where the
picture breaks: a path is better when it is shorter, a packing when its circles are larger. And proving that no better packing
exists at all is a different kind of work from setting a record.

**The surprise.** There was a lot of room left. Our computer search improved 6,071 entries across 21 tables (circles in flat trays,
spheres, and balls in up to six dimensions). By 2026-10-18 others had improved 1,974 of them (sometimes by taking a record
packing of more circles and removing the extra ones) and matched 34. We no longer claim those 2,008; each, with its
source, is in [SUPERSEDED.csv](SUPERSEDED.csv).

**What nobody knew.** The best known packings of 16 circles in an equilateral triangle date from 1995 (Melissen &
Schuur; Graham & Lubachevsky). As far as our search of 2026-09-26 found, nobody had proved them best; proofs existed
for N up to 15 and for the triangular numbers (3, 6, 10, ...).

**Where we are.** **4,063** of our records were still the best known on 2026-10-18, each checked by both programs. A
record says "nobody has found better", not "nothing better exists", and any of them may still be improved. For 16 circles in a
triangle we went further: an exact search, with certificates in exact fractions, proves that no packing has a larger radius than the 1995
one, so it is **optimal**. Two such arrangements are known, and the proof does not say which is optimal, or whether
both are. Nothing here is peer reviewed; full limits below.

**Why it matters.** Anyone can check a claimed record with exact arithmetic, and a finite computer search closed a
question about infinitely many arrangements of 16 circles.

**Magic-trick line.** Sixteen coins in a triangle can sit in infinitely many ways, yet a finite list of exact checks
proves that none of them has a larger radius than one first found in 1995.

**Ceiling line.** Records, not proofs of the best possible, for all but one case: 2,008 have already been improved or matched by others, and the rest
may be too. Only 1,340 packings are proved to be at least as good as every small nudge of them; the 16-circle proof does not pick between the two
known arrangements.

</details>

If you want to build on this: `python verify.py` (standard library only, about 5-15 minutes)
re-checks every record and should end with `TOTAL: 6071 / 6071 verified by both checkers`. To test a packing of your
own, see "Reproduce and reuse".

![Six record packings of equal circles in a rectangle, a right triangle, a quarter circle, a half circle, a regular pentagon and a regular 15-gon](figures/packing_gallery.svg)

*Six of the record packings that were still the best known on 2026-10-18, one per container shape, drawn from the certificates in this repository. In each, equal circles are as large as possible without overlapping each other or the edge. The percentage is how much larger the radius is than the published record before it. Most gains are small (here 0.014 % to 0.37 %); the pictures show new arrangements, not new kinds of packing.*

## At a glance

*The exact claims, for specialists. Terms are explained in "How it works" and "Words you will meet".*

- **Records.** 6,071 packings released (by v2.6, 2026-09-26; v2.7 added the proof) in 21 Packomania tables: rectangles, triangle, quadrant, semicircle,
  square, regular 5-, 6-, 15- and 16-gons, spheres in a cube and in a sphere, balls in the 4-, 5- and 6-ball. On
  2026-10-18: 1,974 improved by others, 34 matched, 4,063 still best-known.

  | table | released | since improved | since matched | still best-known |
  |---|---|---|---|---|
  | `csq` (square) | 2,213 | 1,727 | 0 | 486 |
  | `scu` (spheres in a cube) | 455 | 189 | 34 | 232 |
  | `hsp6` (6-D balls) | 77 | 54 | 0 | 23 |
  | `hsp5` (5-D balls) | 169 | 3 | 0 | 166 |
  | `ssp` (spheres in a sphere) | 587 | 1 | 0 | 586 |
  | the other 16 tables | 2,570 | 0 | 0 | 2,570 |
  | **total** | **6,071** | **1,974** | **34** | **4,063** |

  ![Stacked bar chart: records released per container, split into still best known, since improved by others and since matched](figures/scoreboard.svg)

  *Every released record, per container, split into those still the best known on 2026-10-18 (blue), those others have since improved (orange) and those since matched (green). The number at each bar is "still best known of released". Most of the 1,974 improved records are in the square table (1,727 of 2,213); 34 cube records were matched. We no longer claim any of these; each is listed with its source in SUPERSEDED.csv.*

- **Certificates.** Exact, verified by two independently written checkers (pure rational arithmetic, or exact integer
  tests for spheres and balls; irrational walls by exact algebra or rigorous rational enclosures).
- **Local optimality.** For 1,340 packings, two checkers prove that no small nudge gives larger circles (radius at most ours +
  Delta within an explicit distance rho; Delta <= 3e-22 r). The other 4,731 are not claimed locally optimal.
- **Proof, N = 16 in a triangle.** Proved by exact search (exact branch-and-bound plus exact rational certificates):
  r16 = 0.0786557494924822861883484505248561..., enclosed to within 3.6 x 10^-34. The certificate encloses both known
  optimal arrangements and does not decide between them. Optimality was known for N <= 15 and every triangular number; for N = 16 the repository's literature search found no earlier proof. Write-up: [proofs/triangle16/](proofs/triangle16/).

![The two known best packings of 16 circles in an equilateral triangle, sharing 11 circles and differing in 4, each with one loose circle](figures/triangle16_two_optima.svg)

*The two known best packings of 16 equal circles in an equilateral triangle (found in 1995 by Melissen & Schuur and by Graham & Lubachevsky), drawn from this repository's proof certificate. Our computer-assisted proof shows that no packing has a larger radius: r = 0.078655749492... for a triangle of side 1. The two arrangements share 11 circles (blue) and place 4 differently (orange); arrangement A is shown mirrored so the shared circles line up. The dashed circle is loose and can move inside its hole; one valid position is shown. Lines mark the 20 circle-to-circle contacts the proof uses. The proof does not say which arrangement is optimal, or whether both are.*

Every version's details, claim policies, prior art and credits: [TECHNICAL.md](TECHNICAL.md).

## What we do not claim

- A record is not a proof of optimality. Only N = 16 in the triangle is proved optimal here; 1,340 packings are
  certified locally optimal (no small nudge gives larger circles, up to a margin of at most 3e-22 of the radius), which is weaker.
- 2,008 released records have since been improved or matched by others. The "still best-known" count is as of 2026-10-18.
  Some sources could not be checked (paywalled data, one repository that reports re-polishing an unnamed set, and
  Packomania's queue of submissions that are not public yet); any of these may change the count.
- Correction (credit): the zig-zag theorem we published in v1.4 as our own is Lemma 3 of M. Ruda (1970). The 58
  rectangle entries we called "newly proven" are his results, and our proofs for 4 circles in the 1 x 0.8 and 6 circles
  in the 1 x 0.6 rectangles are later, independent, machine-checked proofs of his statements.
- Correction 2026-11-17: versions up to 2.7 said optimality in the triangle was also known for N = 20 (Payan 1997).
  That was wrong: Payan (1997) proved N = 14 and announced a proof for N = 20 that was not published (Payan 1997,
  Section 8). The sentences have been corrected in this README, TECHNICAL.md and proofs/triangle16/README.md.
- 331 packings larger than the website's were not claimed, because two papers (Lai, Hao, Yue & Zhou 2025; López & Beasley
  2011) had better or unpublished values there.
- The triangle proof encloses the optimum but does not say which of the two known arrangements is optimal, or whether
  both are, and proves nothing for other N.

## How it works

### The idea

![Before and after: 10 equal circles in a 1 x 0.8 rectangle, the published packing and ours](figures/ba_crc_800_10.png)

Better packing is a search problem with a strict referee at the end.

```mermaid
flowchart LR
  A[Published record<br/>from Packomania] --> B[Computer search<br/>nudge, shake, re-solve]
  B --> C[Candidate packing<br/>radius a bit larger]
  C --> D[Two separately written<br/>exact checkers]
  D --> E[Literature gate<br/>papers beyond the website]
  E --> F[Released record]
  F --> G[Later improved or matched?<br/>moved to SUPERSEDED.csv]
```

### A worked example

The search moves the centres of the N circles so that the smallest gap, circle to circle or circle to wall, keeps
growing. It alternates small steps (linear programming, a standard method for improving many linked quantities at once, on the gaps that matter) with big jumps (move the circle with the
fewest contacts into the largest hole), and keeps only improvements.

A worked example: 10 equal circles in a rectangle 1 wide and 0.8 tall (table `crc_800`, the picture above).

| | radius |
|---|---|
| Packomania record | 0.134224258574381790065222795652 |
| ours | 0.134722358359009814268885166349 |
| gain | +0.371 % (a new arrangement) |

The certificate `crc_800_10.txt` is just the radius and ten centres, written as decimals. Checker A reads every decimal
as an exact fraction and tests two things: every circle lies inside the rectangle, and every pair of centres is at
least two radii apart. No floating point takes part in any decision. Checker B, written separately, does the same in
its own way. A record counts only if both say `IMPROVES`, and only if the gain is more than one part in 10^10; smaller
gains count as ties, because published values can be low in their last digits.

## Reproduce and reuse

Questions this lets you answer:

- What is the best-known radius for N equal circles in one of these 21 containers, and where are the centres?
- Is a packing you found really valid, and is it larger than a given radius? (Feed it to our exact checkers.)
- Which of our released records still stand?

**Verify every record** (Python 3.9+, standard library only; about 5-15 minutes on 12 threads):

```
git clone https://github.com/Hashirama1337s/moki-julio-circle-packing
cd moki-julio-circle-packing
python verify.py
```

Expected last lines: `TOTAL: 6071 / 6071 verified by both checkers` and `FAILURES: none`. It checks the packings as
released; it says nothing about which were later improved (that is `SUPERSEDED.csv`).

**Check one packing, or your own.** A certificate is a text file: first line `r <radius>`, then one line of
coordinates per centre, in Packomania's frame (for `crc_800`: width 1 x height 0.8, centred at the origin).

```
python -c "import zipfile;zipfile.ZipFile('certificates/crc_800.zip').extract('crc_800_10.txt')"
python checkers/certify_circ.py rect:0.8 crc_800_10.txt 0.134224258574381790065222795652
python checkers/verify_exact_rect_quad.py rect:0.8 crc_800_10.txt 10 0.134224258574381790065222795652
```

Both end with `VERDICT: IMPROVES`. Replace the file with your own packing and the last number with the radius to compare against.
Other containers have their own checkers (listed in [TECHNICAL.md](TECHNICAL.md), "Verify it yourself").

**Which records still stand?** From the two CSV files:

```python
import csv
released = list(csv.DictReader(open('MANIFEST.csv')))
gone = {(r['table'], r['N']): r['status'] for r in csv.DictReader(open('SUPERSEDED.csv'))}
standing = [r for r in released if (r['shelf'], r['N']) not in gone]
print(len(released), 'released;', len(gone), 'since improved or matched;', len(standing), 'still best-known on 2026-10-18')
sq = [r for r in standing if r['shelf'] == 'csq']
print('square, still standing:', len(sq), '- first few N:', [int(r['N']) for r in sq][:5])
```

It prints `6071 released; 2008 since improved or matched; 4063 still best-known on 2026-10-18` and 486 for the square.

## Words you will meet

- **Packing** - equal circles (or spheres, or balls) placed in a container without overlapping.
- **Radius** - the common size of the circles; bigger is better for the same N.
- **Best-known record** - the largest radius anyone has published for that N and container.
- **Certificate** - the file of centres and radius that lets anyone check a claim.
- **Exact checker** - a program that decides with fractions or whole numbers, so rounding cannot fool it.
- **Improved / matched** (`BEATEN` / `TIED` in the CSV file) - a newer packing more than 10^-10 (relative) larger / within 10^-10.
- **Locally optimal** - no small nudge of the circles gives a larger radius (here: up to a margin of at most 3e-22 of
  the radius).
- **Computer-assisted proof** - a proof in which a computer checks a huge but finite list of cases exactly.
- **Hypersphere / 4-, 5-, 6-D ball** - the same idea in more than three dimensions; distances are computed the same
  way, with more coordinates.

## People carrying these questions further

With thanks. The records and proofs here are meant to be used and improved. We have not re-run these works, and none is a
review of this repository. The exact versions we read are in a [dated record](https://hashirama1337s.github.io/for-human-reviewers/outside-work-2026-12-23.md)
(23 December 2026, SHA-256 `f4ddd4e1bccd417b15e49269462c1ceeab17af7139d142933b2833f6d915dbea`).

- **seshat1789** ([Leaps in Bounds, pull request 490](https://github.com/daniel-munro/leaps-in-bounds/pull/490)) gives Lean
  proofs for 17 and 20 circles in a triangle, and a note on the two arrangements of 16 circles.
- **F. van den Berg** ([Zenodo](https://doi.org/10.5281/zenodo.25295678)) gives a second, separate verification for 20 circles.
- **Benjamin Meadows** ([packing-records](https://github.com/TheBenMeadows/packing-records)) compares sphere packings with
  this collection. Of the 48 cases listed there where ours was already equal or better, 21 have since been improved, starting
  from our files.
- **Kerem Özdemir** ([Zenodo](https://doi.org/10.5281/zenodo.23685335)) compares circle packings in the isosceles right
  triangle with ours, and gives ten that are larger than every public value the author found.

## Open doors

Questions this work leaves open, with pointers to the files in this repository that help someone start.

- **Do the two best arrangements of 16 circles in a triangle have exactly the same size.** Two different arrangements of
  16 circles have been known since 1995; Graham and Lubachevsky describe them as equivalent packings that differ in the
  placement of four circles. Our proof puts both into the same interval, less than 4 x 10^-34 wide, around the best
  possible radius, but it cannot tell whether their exact radii are equal, so it does not say whether one of them, or
  both, are optimal. *Status:* answered since, if the argument stands (updated 23 December 2026): a computer-assisted
  [note by seshat1789](https://github.com/seshat1789/leaps-in-bounds/tree/46c0827775ef59a3375bc97eb40e72207f7b3d0e/research/circle-in-equilateral-16),
  which compares the two arrangements from our enclosure, reports that both have exactly the same size. It states that
  it has no outside review or Lean proof; we have not checked it. *Start here:*
  [proofs/triangle16/](proofs/triangle16/): clusters 0 and 1 are the two arrangements, each held in place by 33 contacts
  (20 circle-to-circle, 13 circle-to-wall) with one loose circle; writing those contacts as exact equations and comparing
  their solutions is one route to the answer. *Ceiling:* the case N = 16 settled completely, including which arrangements
  are optimal.
- **Is the best-known packing of 17 circles in a triangle optimal.** Proofs exist for up to 15 circles, for the triangular
  numbers, and (here) for 16. Our search engine already gives an upper bound for 17 within about 1 part in 10,000 of the
  best-known value (3 - sqrt 3)/6, but that run was checked by one checker only and is not a proof; 18 and 19 were not
  decided (for 18, a second arrangement comes within 4 x 10^-7 of the best). *Status:* answered since our search of
  17 November 2026 (updated 23 December 2026): a Lean proof by seshat1789 shows that the best-known packing is optimal,
  in the Leaps in Bounds database
  ([pull request 490](https://github.com/daniel-munro/leaps-in-bounds/pull/490), December 2026). We have not re-run it. *Start here:* section 9 of [proofs/triangle16/](proofs/triangle16/)
  and its engine `tri_engine.py`, two tree checkers and local-certificate tools; what was missing for 17 here is the step that
  pins down every near-best arrangement and certifies it locally. *Ceiling:* 18 and 19 circles, for which the same author
  has posted arguments for review.
- **Packings that can still wiggle at first order.** Of the 4,731 packings without a local-optimality certificate, 1,012
  have a "first-order flex": a small sliding or buckling motion that the first-order test cannot rule out. We did not
  check whether those motions can actually make the circles larger. *Status:* UNTESTED observation from this work (not
  attempted here). *Start here:* [LOCAL_OPTIMALITY.csv](LOCAL_OPTIMALITY.csv) (verdict per packing; these are the rows
  marked `NOT_RIGID`), `checkers/lopt.py` (the theorem is in its docstring) and `checkers/verify_lopt.py`. *Ceiling:*
  either many more packings certified locally optimal, or explicit small motions that improve some of them.
- **Local optimality for spheres and higher-dimensional balls.** The "no small nudge gives larger circles" certificates were made only
  for circles in two-dimensional containers; for spheres in a cube or a sphere and for balls in 4 to 6 dimensions they
  were not attempted. *Status:* UNTESTED observation from this work (not attempted here). *Start here:* the certificates
  in `certificates/`, the exact ball and cube checkers in `checkers/`, and `checkers/lopt.py` as the two-dimensional model
  to extend. *Ceiling:* certified local optimality for the sphere and ball records that still stand.
- **Do 20 circles fit in a triangle no better than 21.** Twenty-one circles fit perfectly in a triangle as a stack of rows
  (6, 5, 4, 3, 2, 1). A conjecture attributed to Erdős and to Oler says that removing one circle never lets the rest fit
  in a smaller triangle; at our release it was proved for 3, 6, 10 and 15 circles minus one, but not, in print, for 21
  minus one. *Status:* answered since (updated 23 December 2026): a Lean proof by seshat1789 (Leaps in Bounds,
  [pull request 490](https://github.com/daniel-munro/leaps-in-bounds/pull/490)) and a separate computer-assisted
  verification on [Zenodo](https://doi.org/10.5281/zenodo.25295678) (16 December 2026) both cover 20 circles; we have
  checked neither. History: announced by Payan (1997, Section 8: 'the proof being far too long, we will
  not present it in this article'), never published as far as our search of 2026-11-17 found. *Start here:* the engine and checkers in
  [proofs/triangle16/](proofs/triangle16/); unlike 16, the best packing of 20 has a hole, so the local stage has to
  certify a whole family of positions rather than one point. *Ceiling:* the next case of a named conjecture from 1961,
  proved by computer and checked by two programs.

## How to cite

```
Moki & Julio (2026). New best-known packings of equal circles, spheres and hyperspheres in twenty-one Packomania containers (6,071 released; 4,063 still best-known on 2026-10-18). Version 2.7.1. Zenodo. https://doi.org/10.5281/zenodo.22981305
```

The DOI always resolves to the newest archived version. Machine-readable: [CITATION.cff](CITATION.cff).
Code (`verify.py`, `checkers/`, `solver/`, `figures/make_figures.py`): MIT (see `LICENSE-CODE`); everything else CC BY 4.0 (`LICENSE`).

Release note - v2.7.1: adds Open doors and figures; corrections dated 2026-11-17; no change to the certified results.

## Related projects

- [szilassi-12](https://github.com/Hashirama1337s/szilassi-12): two theorems about polyhedra in which every face touches every other
- All projects: [the Moki & Julio lab map](https://github.com/Hashirama1337s)

---

*Prepared with AI assistance; what was checked, and by what, is stated above.*
