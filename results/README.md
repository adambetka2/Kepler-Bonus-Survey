# Results kept in git

Lean, verifiable records of the completed 406,547-source survey, bounded
development experiments and the M/K programme's target lists. Full survey
evidence stays on the server (`/srv/kbonus/survey`) and in the Mac export
(`/Volumes/discPCIe/kbonus`); see `../docs/survey-results.md`.

- `kbonus-20261010/`: final BOI catalogues as gzip with original SHA-256 values
  in `lean-backup-index.json`, the compact outcome ledger of all 99,505
  proposals, frozen policies, bindings, verification receipts and the survey's
  completion record `summary.json`.
- `boi-release-20261005.json`: the first BOI release list.
- `boi-validation/`: the 125-entry delivery selection, the manual selection,
  the catalogue flags and the validation record described in
  `../docs/boi-validation.md`.
- `experiments/`: development-pilot measurements and links to preserved local
  evidence; these are not survey outcomes or discovery claims.
- [v2 SAP proposal catalogue](mk-sap-proposals-20261019.csv) contains all 17,940
  detector proposals on 9,182 sources. The 144 archived signal ledgers supply
  the ephemeris, disposition, failure stage and reason for each proposal.
  Period and duration are in days. The epoch is BKJD (BJD_TDB − 2454833).
  `source_id` is the Gaia DR3 identifier. Read it as text to preserve every
  digit. The KIC column comes from the target list, where zero means unavailable.
  The 663 promoted signals can be joined by `signal_id` to the
  [BOI follow-up table](boi-validation/mk-dispositions-20261025.csv).
- `mk-survey-targets-20261014.csv` and `.json`: the M/K survey's 57,889 target
  rows with the hopeless flag (6,239 skipped, 51,650 queued), and the census,
  noise and criterion record; see `../docs/mk-survey.md`.

A BOI is a pipeline disposition. Nothing here is a validated planet.
