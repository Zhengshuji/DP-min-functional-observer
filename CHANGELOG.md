# Changelog

## Unreleased (0.1.0)

- Initial software release of the exact minimum-order functional-observer solver.
- Migrated the exact Kronecker prototype from `q1-test-temp@a2b058f3` unchanged into
  `vendor/q1_paper2_general.py`; baseline outputs are stored in `baseline/`.
- New package layout: `core`, `kronecker/{reduction,sections,selection,solver}`,
  `verification`, `bounds`, `results`, `api`.
- Public API: `decide`, `optimize`, `find`, `lower_bound`, `verify`.
- Three order models: `row-slots`, `row-full-rank`, `output-independent`.
- Independent verifier for (5a) and (5b) over every finite complex `λ` (Smith form), plus
  prescribed-row and model-rank checks.
- Test suite: 8-dimensional Paper II baseline (`q_min = 4`), acceptance example (`q_min = 2`),
  model spectra, tamper rejection, degenerate inputs.
- Known gaps: row-slot bit complexity is a candidate theory result; observer-matrix
  reconstruction (Sylvester/pole placement) is deferred to 0.2.0.
