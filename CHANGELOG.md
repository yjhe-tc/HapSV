# Changes

## 1.0.1

- Combine the research phasing implementation 0.2.3 and INS/DEL caller 0.2.0rc1 under the `hapsv phasing` and `hapsv call` commands.
- Move dependencies on internal code into the `hapsv` package. Leave standalone `hapsv_phasing` and `cuteHap` installations untouched.
- Remove the hard-coded reference and study directories. Joint phasing accepts `-r` or `HAPSV_REFERENCE`. The caller accepts an explicit sample name or uses the BAM sample name and then the fallback `SAMPLE`.
- Add caller preflight, indexed empty output support, synthetic workflow tests and an output comparison script. Experimental verification and benchmarking do not run as part of a call.

Historical HG002 results belong to the research builds. Before reporting results for this version, compare outputs from both versions on the same inputs.
