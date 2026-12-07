# Package repository migration

Prepared 2026-12-07 from `nirwan1265/GraphNeuralNetwork` at commit `4f2e2afe73a4756fd2e1f15f262b30a869f1c0f1`. This repository starts with its own Git history; the original repository is not altered or imported.

Included: package code, relevant tests, 13 prepared benchmark datasets, essential COVID/nitrogen inputs, the two biological workflows, frozen metric/member records and published network figures. Excluded: manuscript/TeX/bibliography, source-paper PDFs, exploratory experiment sweeps, old GCN outputs, duplicate data, model caches, environment directories and multi-gigabyte prediction lists.

`migration_manifest.json` records the source path, destination path and original SHA-256 of every selected source file. Some scripts/documentation are adapted for the standalone layout; these source hashes identify provenance rather than asserting all adapted destination files remain byte-identical. Raw source inputs and frozen metric CSVs are copied unchanged.

The software remains MIT licensed under Nirwan Tandukar. Third-party copyright and dataset attribution are retained. This repository uses filtered raw ACAT as the documented recommendation and preserves GCN APIs as optional comparisons. No study inference or benchmark model training was rerun; validation uses the synthetic package tests and a small smoke test.
