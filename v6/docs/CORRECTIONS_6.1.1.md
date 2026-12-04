# Changes since the 6.1.0 pilot

Version 6.1.2 builds on the 6.1.1 review of the human lung adenocarcinoma simulator. Historical pilot outputs used the software and configuration recorded with each run.

| Setting | Behavior in the public release |
| --- | --- |
| Numerical precision | Laya uses FP32 by default. Use `--precision native` to request its device-dependent mixed-precision behavior. Each run records its effective device, Laya version, Torch version, precision and checkpoint fingerprint. A change of device during inference stops the run. |
| Low RNA counts | The supplied lung contexts declare `scoring.qc_fail_policy = "lineage_baseline"`. Cells below the transcript threshold keep their lineage hazards without expression-based modulation. Older contexts that omit the field retain their original behavior. |
| Starting cycles | The default recognizes the exact supplied label `Tumor_proliferating`. Other naming schemes require an explicit mapping in `--cycle-config`. A reviewed sample label can be absent from one ROI. Initial phases are model assumptions. |
| Biological time | The simulator checks the decision interval against the baseline hazards. Incoming signals can reduce the safe interval as the run proceeds. Check `completed` and `error` in each report. Mitosis waits until the cycle is due and a division is permitted. |
| Matched controls | `control-arm` can use fixed acceptance by event channel. When comparing runs, `compare-arms` checks their input and trajectory settings, including seeds. `probe-evidence` evaluates model responses on recorded inputs. A close control trajectory or an insensitive response limits the biological interpretation. |

For new samples, document the annotation source, starting cycle policy, signature coverage, timing assumptions and software version. The supplied kinetic rates are exploratory. Cross-device numerical differences remain possible, even in FP32.
