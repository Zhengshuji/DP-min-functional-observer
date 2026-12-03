# Baseline provenance

- Original repository: `Zhengshuji/q1-test-temp`
- Baseline commit: `a2b058f389d0e93cf2469f8c95294bddf940cda8`
- Original path: `workspace/kronecker/verification/general_solver/q1_paper2_general.py`
- Original size: 41,591 bytes / 879 lines
- Vendored copy: `vendor/q1_paper2_general.py` (byte-identical)
- Local source checkout used: the `q1-test-temp` working tree at the same commit.

## Baseline commands and results

| Command | Result |
|---|---|
| `python q1_paper2_general.py --self-test` | exit 0, PASS (Paper II example, similarity covariance, multicolumn section selection, exact root strata, row-model regressions) |
| `python q1_paper2_general.py --example` | n=8, right indices [2,2], feasible orders [4..8], q_min=4, witness verified |
| `python q1_paper2_general.py --example --q 3` | exit 1, `DEC(q=3) = False`, q_min=4 |
| `python q1_paper2_general.py --example --q 4` | exit 0, witness with (5a) and (5b) True |

Raw outputs: `self-test.txt`, `example.txt`, `example_q3.txt`, `example_q4.txt`.
