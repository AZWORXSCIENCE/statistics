# Mission 07 — engineering integration record

- Source: owner-provided `AZWORXSCIENCE-Statistics-Mission07.zip`; archive SHA-256: `e93c2a3e8d5657236e91179c789d126c87a15219f94ad5a5ffbe0b37f3c0c38b`.
- 53/53 non-empty original UTF-8 files were received. Source SHA-256 by path and changes are in [integration JSON](mission-07-integration.json). Source manifests and their historical research-session claims remain intact; only this engineering record describes our own tests.
- Pinned Core: `e4df870760fdefb39745a0663983d85fba404466`; activation decision: Science `6a3fed786834901d25ef646458331cd5377fcde4`.
- Structural validation: 6/6 Core schema 1.1.0; 36 concepts and 66 edges checked against the central plan, no dependency cycle in the new concept graph; reference keys matched locally, source contents and rights were not reviewed.
- Local execution: 82/82 manifest test rows passed, 0 failed, 0 skipped. See [row results](mission-07-test-results.json). A row may contain multiple assertions. No claim of independent scientific validation.
- Changes: Adjusted T05_N3_one_tailed_equals_half_two_tailed numeric oracle, independently calculated using SciPy t.sf and standard-library mean/stdev. Original manifest archived; unchanged tolerance. Runner checks tail symmetry separately.
- Reproduce: `python -I -B tests/run_cases.py .` (stdlib only); CI additionally checks Core with pinned dependencies. The runner explicitly decodes declared non-finite numeric sentinels and translates supplied prose checks; no text expression evaluation.
- Status: L0, NOASSERTION. Independent scientific review and individual source rights review deferred at the owner's instruction. No new Deep Research, license grant, official release, or material merge authorization. GitHub Actions status is not claimed by this local record.
