# Registry schema

One file per problem: `registry/problems/<ID>.yaml`, where the file name equals `id`. `scripts/build_registry.py` validates every file and regenerates `problem_registry.json` and `PROBLEM_INDEX.md`.

## Required fields

| Field | Meaning |
| --- | --- |
| `id` | Capitals, digits and hyphens, e.g. `QOP-A727`, `Q-04`, `QOP-4765` |
| `title` | Short name |
| `statement` | The exact original question, as stated by its source |
| `resolution` | `unknown`, `closed` (closed by this project) or `closed_external` (closed by others) |
| `workflow` | One of `active`, `active_manual_agent`, `queued`, `queued_external_repo`, `paused`, `deprioritized_exploratory`, `verified`, `done` |
| `updated` | `YYYY-MM-DD`: the date of the newest information in the file |

## Optional fields

| Field | Meaning |
| --- | --- |
| `sources` | List of URLs or references for the original statement |
| `answer` | Required when closed: the answer in one or two sentences |
| `verification` | What has been established and by what evidence, at the strength the evidence supports |
| `imports` | Published results the argument depends on |
| `external` | `acceptance`, `priority`, `status_checked`, `last_review` |
| `external_problem_references` | Matching entries in upstream banks (`frontier_science`, `quantum_open_problems`, `open_physics_problems`, `formal_conjectures`, `pde_physics_problems`) |
| `priority_heuristic` | `low`, `medium` or `high` |
| `links` | Map of names to URLs or repo-relative paths |
| `next_action` | The next high-value move, in a sentence or two |
| `notes` | List of dated notes, newest last |
