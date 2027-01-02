# Observatory state overrides

`observatory_state_overrides.csv` holds manual corrections to the observatory state recorded in the EFD, so that any
notebook under `tracking_hub/ops/` can read the same file and apply the same overrides. Notebooks must not import from
each other, so each notebook reads the CSV itself.

## What this file asks of the observatory states, and what it does not

The Scheduler `ObservatoryState` enums (`OPERATIONAL`, `WEATHER`, `DOWNTIME`, `FAULT`, ...) record how the time was
used. They are read first and are never edited: this file does not change the EFD, and `states` keeps the EFD
vocabulary so anything that reads it like the Scheduler topic keeps working.

The ROSP-24 ledger (ROSP-9, 11, 12) is a layer on top of the states. Everything the states do not say — engineering vs
survey, calibration blocks, idle time, which subsystem a fault belongs to — comes from program and visit metadata
(scheduler blocks, `observation_reason`, ConsDB visits, CSC summary states), not from the state enums. The one
thing the ledger asks of the state system is a planned/unplanned split of `DOWNTIME` (ROSP-48); until that exists, the
`planned_downtime` column here carries it.

This file is the one place where the ledger deliberately departs from a recorded state: periods where the EFD record is
missing (`UNKNOWN` from mid-July 2026) or known to be wrong, and fault time whose subsystem the recorded state cannot
give (see `kind` below). Each row names its evidence (`source`) so the departure is
auditable, and the file version is recorded with every report that uses it. A corrective path for the EFD record itself
is being discussed in OBS-2062; if that lands, rows here become redundant rather than contradictory. Reviewers of the
state semantics (ROSP-24) only need to check this boundary: does any row here contradict a state that was recorded
correctly?

One row per override window. A night may have several rows, and a window may lie anywhere inside a night (or, for an
`episode` row, span several nights):

| Column | Meaning |
|---|---|
| `day_obs` | UT date (YYYYMMDD) of the observing night; the dayObs of `start_utc` |
| `start_utc`, `end_utc` | Window, any UTC time to the whole second (ISO, no zone). A whole-night row is 12:00 UT on `day_obs` to 12:00 UT on the following date, which covers the whole -12 to -12 deg night. |
| `kind` | What the row does (see below): `state`, `group` or `episode` |
| `states` | `state` rows: EFD observatory states in force for the whole window, `\|`-separated (e.g. `DOWNTIME\|WEATHER`). Empty on `group` and `episode` rows. |
| `planned_downtime` | `state` rows: `TRUE` if a `DOWNTIME` in this row is planned (scheduled) downtime; `FALSE` is unplanned. Empty on `group` and `episode` rows. |
| `category` | `state` rows: ROSP-24 category attributed to the window: `B1`, `B2a`, `C1`, `C2`, `C4`, `C5`, `D1`, `D2` or `D4` (see below). Empty on `group` and `episode` rows. |
| `group` | ROSP-24 v1.0 fault group, from a fixed list (below). Empty on weather (`C`) and planned (`B`) rows. |
| `source` | Where the override came from: the evidence for the row |
| `notes` | Free text |

### `kind`

- **`state`**: replaces the recorded state inside the window. Every row of the file before ROSP-58 is a `state` row.
  `state` windows may not overlap each other. Outside the window the recorded state stands.
- **`group`**: sets the fault group for the fault episodes the window overlaps (by more than 1 s, see below) and for
  any other D1/D2 time inside the window, such as a start-up overrun that is not part of a fault episode. It leaves
  the recorded state alone.
- **`episode`**: sets the group for a whole fault episode; the window runs from the start to the end of the episode
  and may span nights.

`group` and `episode` rows never replace the recorded state, so a reader that has no subsystem attribution
(ROSP-9) ignores them. Readers that attribute faults (ROSP-11, ROSP-12) apply a `group` or `episode` row to an episode
only where the window overlaps it by more than 1 s (row times are whole seconds), and a D1/D2 `state` row or an
attribution-only row does not end, split or remove a fault episode.

### `group` vocabulary

Spelled as in `rosp11_ledger.py`: Telescope mount and structure; Optics and active optics; Camera; Dome and enclosure;
Facility utilities; Safety systems; Observatory control software; IT, networks and data services; Operations decision;
Site and external. Weather rows (`C1` to `C5`) carry no group, even where measured weather inside a `C5` row finds
time the ledger charges as `D4`: the ledger gives that time `Site and external` (ROSP-58 decision 4).

### Measured weather

A `state` row replaces the *recorded state*, not the weather record. Readers that use measured weather (ROSP-11: tower
and allskycam) still count measured weather inside an override window as C; the 20261028 `D4` pieces rely on this
(see Current contents). A reader with no measured-weather rule (ROSP-9) counts the whole window as the row says.

## ROSP-24 categories

`states` stays in EFD vocabulary, so anything that reads it like the Scheduler topic keeps working. `category` holds the
ROSP-24 attribution that ROSP-9, 11 and 12 report by. ROSP-24 precedence is B1 -> C -> B2 -> D -> E -> A -> F, which is
*not* the Scheduler-style priority (`DOWNTIME` > `WEATHER`). A row maps to a category as follows:

| Row | Category |
|---|---|
| `DOWNTIME` or `DOWNTIME\|WEATHER`, `planned_downtime = TRUE` | **B1** planned downtime |
| Any other row containing `WEATHER` | **C**: C1, C2, C4 or C5 (below) |
| `DOWNTIME`, `planned_downtime = FALSE` | **D4** unplanned downtime (declared, no attempt to go on sky) |
| `FAULT` | **D1** or **D2** fault (short or long, ROSP-49), with its `group`; **B2a** where the fault was deliberate |

Because B1 comes first, weather during planned maintenance does not count against allocations. It is kept as
`DOWNTIME|WEATHER` with `planned_downtime = TRUE` so the weather stays in the shadow record for year-over-year statistics.
Do not read `DOWNTIME|WEATHER` with `planned_downtime = FALSE` as downtime: the storm block 20260715 to 20260831 is **C1**
(catastrophe/weather downtime, as in the ROSP-42 table).

The `WEATHER` categories are different evidence behind the same state:

- **C1**: catastrophe/weather downtime, from the ROSP-42 table; also a closure for conditions on the operators'
  observation (night report, narrative log), where the row confirms a recorded `WEATHER` state (20261026, 20261208,
  20261217).
- **C2**: thick cloud where the regime does not close for cloud.
- **C4**: CFOps summit-access road closure.
- **C5**: weather loss at the neighbouring observatories. Rubin is marked lost when all three observatories (Gemini,
  SOAR, Blanco) lost the night, or when Gemini and SOAR were both closed with Blanco open. **Missing data:** when Gemini
  has no data, SOAR decides, i.e. a night where SOAR reports >50% weather loss is C5 whether or not Blanco was open
  (20260908, 20260909, 20260911).

## Current contents (127 rows, 20260630 to 20261222)

### Before ROSP-58: 103 whole-night `state` rows, 20260715 to 20261025

| dayObs | States | Source |
|---|---|---|
| 20260715 to 20260831 | `DOWNTIME\|WEATHER` | Erik Dennihy (mid-July to 1 Sep). Extreme weather event: the observatory was down, and this period is deliberately not counted against availability. |
| 20260901 to 20260913 | `WEATHER` or `DOWNTIME` | `ROSP-53_Aggregated_Weather_Loss.csv`, column "Rubin Nightly Weather Loss Projection" (TRUE = `WEATHER`). Bus access resumed 7 Sep when weather permitted. |
| 20260914 to 20261004 | `DOWNTIME`, `planned_downtime = TRUE` (B1). `DOWNTIME\|WEATHER` on 20260918 to 20260921 and 20261004, from the ROSP-53 summit-access closures (AC10, AC11, AC12) | Erik Dennihy (planned downtime, 14 Sep to 5 Oct noon UTC to noon UTC, as in ROSP-42) |
| 20261005 to 20261025 | `WEATHER` or `DOWNTIME` | `ROSP-53_Aggregated_Weather_Loss.csv`, same column |

### Added by ROSP-58 (2026-12-01)

The candidate rows are Brian Stalder's, from the ROSP-11 run at 901b456 (allskycam deep index through 20261129); the
`source` and `notes` columns name the evidence of each row.

- **Group on the off-sky `D4` rows** (11 rows: 20260904 to 07, 20260912 to 13, 20261009, 20261015 to 17, 20261024):
  `Site and external`, storm recovery. Decided with Erik Dennihy on 2026-12-01; Sandrine Thomas's agreement asked.
  The `C5` rows (20261010 and the other October rows) stay as weather rows with no group.
- **State corrections after the return to sky** (`state` rows): 20261028 (4 `D4` pieces, Operations decision, between
  23:57:35 and 08:09:00 UTC; the recorded `WEATHER` is wrong for them, and measured weather keeps 5.50 h as C),
  20261108 (`D4`, Facility utilities), 20260630 (`B2a`, deliberate mirror fault), 20261121, 1124 and 1125 (camera
  fault recorded under `WEATHER` with the sky clear and the tower within limits: `D2`, Camera), 20261126 (two `D1`
  windows, Dome and enclosure), 20261127 (`D1`, Dome and enclosure), 20261129 (`D1`, Telescope mount and structure) and 20261201 (camera
  cryo / HCU shutdown recorded under `WEATHER` with the sky clear: `D1`, Camera).
- **Group corrections** (`group` rows): 20261101 and 20261102 (rotator, Telescope mount and structure), 20260707
  (Camera), 20261127 (start-up overrun, Optics and active optics) and 20261128 (Operations decision; a no-op once
  ROSP-11 attributes it automatically).
- **Episode correction** (`episode` row): the Camera FES fault and PCS chiller failure, 2026-11-15T07:27:05 to
  2026-11-27T03:11:48 UTC, group Camera.

The ROSP-58 rows are from the first nightly corrections after the return to sky. From 26 October 2026 on the state is
recorded correctly on the summit except where a row here says otherwise; a departure from a recorded state needs a
row with its evidence. The record itself is corrected through OBS-2062.

### Added by ROSP-65 (2026-12-23): 20261222 (TMA could not home the axes)

One `state` row, 2026-12-23T05:51:52 to 08:38:01 UTC (the end of the observable night): `FAULT`, `D2`, Telescope mount
and structure. The TMA could not home its axes (encoder head referencing timeout, FRACAS-492) and the fault was still
open at the end of the night. At 05:51:52 UTC the recorded state was changed from `FAULT` to `IDLE` (operator note: not
`DOWNTIME`, which needs project-management approval), which hid the fault for the rest of the night. There was no
science visit all night, so with the row the night is a whole-night fault: `D2` 5.96 h, and the 1.91 h of thick cloud
measured by the allskycam stays `C2` (ROSP-11 at 5a3975a; without the row: `D1` 4.59 h, `D4` 1.36 h, `E` 0.01 h).

Known limits of the row. The fault is MTMount, but the automatic primary CSC of the recorded `FAULT` stretch stays
MTRotator (from the sticky "were in FAULT" clause of the 22:01 to 00:01 UTC daytime faults); the group is the same. The
ROSP-12 episode still ends at 05:51 UTC, uncensored, with a length of one night: a `D1` / `D2` `state` row with no
recorded `FAULT` under it adds no fault stretch in the ROSP-11 reader, so rows like this on later `IDLE` nights would
not extend the episode until the reader counts them.

This row (ROSP-65) is a method change for ROSP-9 and ROSP-11 (series break at 20261222) and is not yet in the Method
change history or the Decision Log.

### Added by ROSP-65 (2026-12-29): operations-observation `WEATHER` rows, 20261026, 20261208, 20261217

Three `state` rows, `WEATHER`, `C1`, no group. Each confirms a `WEATHER` state that the operators recorded on their
own observation of the conditions, on nights where the measured weather (tower, allskycam) supports only part of the
window. The evidence is the night report and the narrative log:

| `day_obs` | Window (UTC) | Hours | Operations observation | Measured weather inside the window |
|---|---|---|---|---|
| 20261026 | 2026-10-27T01:17:39 to the end of the night | 7.67 | No on-sky observing after precipitation during the day; dome closed, PTC run in the dome | 2.64 h (humidity from 04:49 UTC and the wait after it); allskycam clear |
| 20261208 | Start of the night to 2026-12-09T05:24:50 | 4.80 | Overcast, thick low cloud; dome closed, in-dome flats until it cleared | 3.14 h of thick cloud (allskycam above 1 mag); the rest reads 0.5 to 1.0 mag or clearing |
| 20261217 | 2026-12-18T01:44:02 to 03:48:00 (dome re-opened) | 2.07 | Initial alignment failed in thick cloud; dome closed, in-dome calibrations until the sky cleared | 1.29 h of thick cloud; the rest reads 0.5 to 1.0 mag |

The rows are there so that the weather attribution rests on named evidence and does not depend on the recorded
state. While the recorded `WEATHER` state counted as C evidence they changed nothing: the windows were already C
(ROSP-11 on main at f53781a with these rows: no night changes by 0.01 h in any category). Since ROSP-67 (decided
2026-12-29; trace in ROSP-63, complete) the `WEATHER` state is not C evidence, and the rows keep 7.46 h in C that
would otherwise move to B2b (6.36 h) and D4 (1.09 h).

Known limits of the rows. A `C1` row is C for the whole window, whatever ran inside it, so each window stops where
on-sky observing resumed: on 20261217 the recorded `WEATHER` flag stays on to 07:36:34 UTC with the dome open and
BLOCK-430 visits running, and that part is left to the recorded state and measurement. On 20261026 the row starts with
the recorded `WEATHER` flag; the first 1.18 h of the night are recorded `DOWNTIME` and stay `D4`. The `C1` label is
"closed by conditions"; with the recorded state the ledger splits the same hours into `C1`, `C2` and `C3`.

Any change to this file is a method change for ROSP-9 and ROSP-11 and a series break: record it in the Method change
history and the Decision Log.
