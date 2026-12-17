# Follow-ups

Build items agreed on 25 Nov 2026, in order. Tick each off with the commit that ships it.

1. [x] **HLA disease associations from the T1K typing.** Celiac disease (HLA-DQ2.5 / DQ2.2 / DQ8, half-DQ2) and
   HLA-B27, reported as risk associations, not diagnoses. Step 10 report section 7, `hla_disease_associations.tsv`,
   and two rows in the couple plain-language summary.
2. [x] **PharmCAT cross-check of the medication card.** Run PharmCAT on each VCF (with Cyrius CYP2D6 and T1K HLA
   passed in as outside calls), compare its CPIC calls gene by gene with `pgx_medication_card.tsv`, and list
   disagreements. PharmCAT also covers genes the card lacks (NAT2, IFNL3, RYR1/CACNA1S, CFTR for ivacaftor).
   Step 11, `results/reports/<label>/pharmcat_crosscheck.md`. First run on 25 Nov (PharmCAT 3.4.0): no
   disagreements for either sample.
3. [x] **Sample identity QC.** Check that each BAM and its VCF come from the same person (`bcftools gtcheck` or
   `somalier`) and that genetic sex matches `config/samples.tsv`. A swapped symlink would otherwise put one person's
   BAM-based calls on the other's card.
   Step 3, `scripts/03_sample_identity_qc.py`, writes `sample_identity_qc.md`. It uses bcftools, which is already
   installed (somalier would need a downloaded binary and sites file): about 2,700 of the VCF's own SNVs are
   re-genotyped from the BAM with `mpileup | call`, and the agreement is counted directly, because `gtcheck` drops
   sites where the BAM call is 0/0, the very sites a swapped BAM fails on. Sex comes from chrX/chrY depth in the BAM
   index and from the VCF's chrX calls. A failure skips Step 10, keeps BAM results off the Step 7/8/11 reports, and
   makes `run_sample.sh` exit 1. First run on 25 Nov: both BAMs match their VCFs (under 0.5% discordant; a
   simulated swap was 57%) and both sexes match.
4. [x] **"What changed since last year" report.** Diff each annual run against the previous one: ClinVar
   reclassifications of carried variants, new or dropped findings, and medication-card changes.
   Step 13 (`scripts/13_annual_snapshot.py`, `scripts/lib/snapshot.py`), run by `run_annual_checkup.sh`, writes one
   snapshot per sample per run to `data/snapshots/<label>/<run_date>.json`. Each holds the carried P/LP, conflicting and
   VUS variants (looked up in the full ClinVar) with class, review status and stars, plus the LoF candidates,
   medication card, HLA associations and PharmCAT calls. It diffs each snapshot against the previous one into
   `changes_since_last_run.{md,tsv}`. ClinVar is still refreshed in place, since each snapshot keeps that year's
   classes. The first snapshots were written on 25 Nov (about 460 tracked variants per sample); the diff is tested on
   synthetic snapshots.
5. [x] **UGT1A1\*28 from the BAM.** The TA-repeat promoter allele is missing from the VCF-based card (irinotecan,
   atazanavir). PharmCAT may cover it if the VCF has it; otherwise count TA repeats from the reads.
   Since Step 11, PharmCAT calls UGT1A1 from a gVCF reference block (>= 10x) across the repeat. That is no
   variant call there, not a read-level repeat count, so the read count is still worth doing.
   Step 10 section 8 (`scripts/lib/ugt1a1.py`) counts the repeat in read pairs that carry both flanking anchors,
   calls the most likely diplotype under a 2% stutter model (at least 10 spanning pairs, log10 likelihood ratio
   >= 2), and the card combines it with the VCF's \*6. Step 11 notes what each side rests on and flags any
   disagreement. A 30x genome gives only 10-25 spanning pairs, so some samples stay unresolved and need a clinical
   UGT1A1 test.
6. [ ] **Storage and backup (owner).** Convert the BAMs to CRAM (about half the size) and keep a second copy off the
   external D: drive. `scripts/bam_to_cram.sh` now converts and verifies each BAM (no-reference CRAM 3.0, about
   two-thirds of the size), and Steps 3 and 10 read CRAMs. The run checklist and the second-copy steps are in
   [storage_backup.md](storage_backup.md). Tick this once both CRAMs are verified and a verified copy exists off D:.
7. [x] **Stop tracking `pharmcat.log`.** PharmCAT appends to it at the repo root on every Step 11 run (sample labels
   and local paths) and it is tracked in this public repo: `git rm --cached pharmcat.log`, add it to `.gitignore`,
   or have Step 11 run PharmCAT with its log inside `data/processed/<label>/pharmcat/`.
   Done all three ways. PharmCAT's bundled `logback.xml` writes `pharmcat.log` to a relative path (the working
   directory), so Step 11 now runs it with `cwd` set to `data/processed/<label>/pharmcat/`. The file is untracked
   and gitignored. It held only sample labels and local paths, so history was not rewritten.
8. [x] **Re-render the PDFs.** The `.pdf` copies in `results/reports/` date from 22 Nov and are made outside the
   pipeline, so they lack Steps 3 and 11 and the UGT1A1 row.
   The 22 Nov copies came from a one-off scratch script (a hand-written Markdown-to-HTML converter, then Windows
   headless Chrome `--print-to-pdf`) for six reports. Step 12 (`scripts/12_render_pdfs.py`) now renders every report
   `.md` the same way at the end of `run_sample.sh` and for the couple in `run_annual_checkup.sh`. Re-rendered on
   25 Nov for both samples and the couple (16 PDFs).

Filed by the overnight session on 30 Nov 2026. These wait on the owner and are not built.

9. [ ] **Run the `tools/` node tests in CI (owner, workflow change).** `node --test tools/` covers the handoff
   notes and hooks but runs only by hand (a few minutes). Proposal: a second job in `.github/workflows/ci.yml` with
   `actions/setup-node` and `node --test tools/`, path-filtered to `tools/**`. This changes a workflow, so it needs
   the rail audit first.
10. [ ] **More blind-spot callers (owner: tool installs, a later push).** Step 10 already covers *SMN1*/*SMN2*
    (SMNCopyNumberCaller), *FMR1* and the other repeat loci (ExpansionHunter), *CYP2D6* (Cyrius) and HLA (T1K).
    `docs/wgs_blind_spots.md` still lists *HBA1*/*HBA2*, *CYP21A2*, *GBA1* and *PMS2* as unhandled.
    **Decided** (D-21, owner, 12 Dec): drop Paraphase, which needs PacBio HiFi reads, not short reads. For short reads,
    try Gauchian (*GBA1*) first and Parascopy later; both are tool installs the owner runs, for a later push. Keep
    every result labelled "screening only, confirm clinically", as the existing callers are.
    - [x] Add *FGF14* (SCA27B) as a custom ExpansionHunter locus with the July 2026 thresholds (the normal upper bound
      lowered from 250 to 179 repeats). Still to build (plan item F-19). Step 10's report line "Screened 31 loci"
      must update its count when the locus is added.
      Done (F-19, PR #113).
11. [x] **Edge cases the new synthetic tests found (owner: they change what reports say).** Three are pinned by a
    strict `xfail` test, marked (xfail); a fix flips that test to a pass.
    **Decided** (Owner, 2 Dec: "Yes the whole batch", to building the open written recommendations in items 11-14,
    leaving out G10 and everything marked "owner decides" or "owner picks").
    - [x] Step 4 `evaluate_personal_call` always takes allele balance from the first ALT's depth, so a `0/2` call at an
      unsplit multi-allelic site gets the wrong balance and tier. It is latent, because inputs are normalized and
      split. (xfail) Recommendation: use the called ALT's depth.
      Done (#47).
    - [x] Step 7 marker genotyping: when the variant VCF has no records on a marker's contig (for example no MT calls
      at all), the error path also skips the gVCF lookup, so a covered reference site shows `NOT_COVERED` instead
      of `REF_CONFIRMED`. (xfail) Recommendation: fix it, so the gVCF lookup still runs.
      Done (#47).
    - [x] Step 9 `_stream_pgs_to_chrom_buckets`: a scoring row whose `other_allele` is an indel and whose
      `hm_inferOtherAllele` is empty is kept as if it were an SNP, so it can match any SNP at that position. (xfail)
      Recommendation: skip such rows.
      Done (#48).
    - [x] Step 9 reference build: a second row at the same position within one score is dropped even if its alleles
      differ. Recommendation: key the rows by position and alleles.
      Done (#48).
    - [x] Step 9 ancestry: with no readable ancestry markers it silently uses EUR. Recommendation: keep EUR as the
      fallback, but say so in the report.
      Done (#48).
12. [ ] **Owner decisions from the overnight audit (30 Nov - 1 Dec).** Fixing any of these changes what a report
    says or which steps run. Items marked (xfail) are pinned by a strict `xfail` test, so a fix flips that test to a
    pass. Recommendations come first in each item, most important first within each group.
    **Decided** (Owner, 2 Dec: "Yes the whole batch", to building the open written recommendations in items 11-14,
    leaving out G10 and everything marked "owner decides" or "owner picks").
    Bullets marked [x] are done; the rest stay open.
    - **Classification and calls**
      - [x] `lib/genomics.py` `is_strong_conflicting`: the regex wants `Pathogenic_(2)`, but ClinVar's CLNSIGCONF
        writes `Pathogenic(2)`, so the couple screen probably never sees a strong conflicting variant. (xfail)
        Recommend: check one record in the reference ClinVar VCF, then accept an optional underscore.
        **Decided** (Owner, 1 Dec: "I approve all the recommendations from the decisions for owner.")
        Done: the check showed the audit was wrong. The local ClinVar GRCh38 VCF (2026-11-22 release) writes every
        CLNSIGCONF entry with the underscore (`Pathogenic_(N)`, `|`-separated), so the old regex already counted
        real records. The underscore is now optional anyway, and the pin is a plain test.
      - [x] Found while checking: CLNSIGCONF also has `Pathogenic,_low_penetrance_(N)` and
        `Likely_pathogenic,_low_penetrance_(N)` (31 entries in that release), which `is_strong_conflicting` does not
        count as P/LP support. Recommend: leave them out (low penetrance is weaker evidence); owner decides.
        **Decided** (D-18, 12 Dec): count them as P/LP support, as `classify_clnsig` does. Done (F-17, PR #108).
      - [x] `lib/pgx.py`: a reference call below 10x or not PASS (`REF_LOW_DP`) counts as confirmed reference for every
        gene except G6PD, while the Indeterminate text says the locus lacked PASS >=10x coverage. (xfail) Recommend:
        treat it as no call, keeping G6PD's male >=6x exception.
        Done (#44).
      - [x] `lib/genomics.py` `normalize_gt_unphased` leaves an unphased `1/0` unsorted, so APOE reads "Unresolved".
        (xfail) Recommend: sort unphased alleles as phased ones are.
        Done (#44).
      - [x] `lib/pgx.py`: a Cyrius alternative with an uncurated allele is silently dropped (`*1/*2;*1/*999` reads Normal).
        (xfail) Recommend: treat any unscorable alternative as ambiguous.
        Done (#44).
      - [x] Newer ClinVar risk terms (`Established_risk_allele`, `Likely_risk_allele`, `Uncertain_risk_allele`) are not
        classified `RISK_OR_DRUG`. Recommend: the owner decides whether they belong in the risk section.
        Done (D-17, F-16): the first two are in, `Uncertain_risk_allele` is left out on purpose (`lib/genomics.py`).
    - **Step 10 (BAM callers)**
      - [x] SMN: with SMN1 CN=2 the interpretation says "silent 2+0 SNP negative" without reading `g.27134T>G_CN`.
        (xfail) Recommend: when that copy number is >= 1, say "possible 2+0 silent carrier, confirm clinically".
        Done (#45).
      - [x] An SV with no flank reads gets depth ratio 0.0 and a DEL reads `CONFIRMED_HOM_DEL`. (xfail) Recommend: a
        no-flank-coverage result.
        Done (#45).
      - [x] Phasing compares one base per site, so cis/trans for indel pairs is unreliable. (xfail) Recommend: mark
        non-SNV pairs "unphaseable".
        Done (#45).
      - [x] ExpansionHunter `NO_CALL` loci count towards "outside normal range". (xfail) Recommend: count them separately.
        Done (#45).
      - [x] Unchecked: whether the GRCh38 catalog names the locus `NOTCH2NLC` where the script has `NOTCH2NL`.
        Checked 12 Dec (W-34): ExpansionHunter v5.0.0's `grch38` and `hg38` catalogs both use `LocusId` `NOTCH2NL`,
        the key `10_bam_blind_spots.py` uses, so the row matches.
      - [ ] Unchecked: whether RFC1 should be classified by repeat size alone (its note says it is motif-dependent;
        the report adds a motif caveat when an allele is expanded).
      - [x] Step 10 writes `hla_disease_associations.tsv` only when there are associations and never deletes an old one.
        Recommend: delete it when there are none.
        Done (#45).
    - **Identity QC and stale results**
      - [x] Step 13 snapshots the HLA associations even when Step 3 failed, unlike Steps 7, 8 and 11. (xfail) Recommend:
        skip them when `bam_results_usable` is False.
        Done (#46).
      - [x] An unreadable `sample_identity_qc.json` counts as "no QC", which lets BAM results through. (xfail)
        Recommend: treat unreadable as FAIL, and keep "no QC" for a missing file only.
        Done (#46).
      - [x] `lib/identity.py` `coverage_ratios` gives `y_ratio` 0.0 when there is no chrY contig, which reads as female.
        (xfail) Recommend: None, so the result is UNCLEAR.
        Done (#46).
      - [x] Step 3 carries over the previous BAM verdict when the link target is missing without checking it is the same
        target. Recommend: carry over only when `alignment_target` matches.
        Done (#46). After a FAIL the check is still carried over, so an unplugged drive can't lift the block.
      - [x] After a failed Step 11 the old `pharmcat_crosscheck.*` stays and Step 13 snapshots it. Recommend: mark it
        stale or remove it on failure.
        Done (#46): renamed to `.stale`, removed by the next good run.
    - **Step 9 and wording**
      - [x] Step 4: allele balance always uses the first ALT's depth (latent: inputs are split). (xfail) Step 7: a marker
        on a contig missing from the variant VCF skips the gVCF lookup and shows `NOT_COVERED`. (xfail) Step 9: an
        indel `other_allele` with an empty `hm_inferOtherAllele` is kept as an SNP (xfail). The reference build
        drops a second row at the same position. Ancestry silently falls back to EUR. Recommendations as in item 11.
        Done (#47 for Steps 4 and 7, #48 for Step 9).
      - [x] Snapshot diff marks a review-status change with equal stars as "down". (xfail) Recommend: "lateral".
        Done (#46).
      - [x] `describe_input_at` calls a `./.` record "a VCF variant call (./.)". (xfail) Recommend: "no call (./.)".
        Done (#46).
      - [x] CYP2C19 diplotypes sort as text (`*17/*2`); B27 in a tie isn't labelled "(tied call)"; Cyrius `none` in lower
        case isn't treated as no call. (xfail each) Recommend: star-number sort, tie label, case-insensitive match.
        Done (#44).
      - [x] Celiac: DQA1\*05 with DQB1\*02:02 (no \*02:01) reports half-DQ2; some labs count it as DQ2.5. Null (N) HLA
        alleles match as their risk allele after suffix stripping. Owner decides both.
        Done (F-11, PR #102 for celiac; #72 for null alleles).
    - **Pipeline behaviour (shell)**
      - [x] `run_annual_checkup.sh` stops at the first sample whose `run_sample.sh` exits 1 (including a Step 3 failure),
        so later samples and Steps 8, 13 and 12 never run. Recommend: run every sample, then 8, 13, 12, and exit 1 at
        the end.
        Done (#49).
      - [x] Should a Step 9 or Step 10 failure stop `run_sample.sh` before Steps 11 and 12? Recommend: make them non-fatal
        like Step 11.
        Done (#49).
      - [x] `run_sample.sh` ignores unknown arguments (a typo such as `--force_norm`). Recommend: reject them.
        Done (#49).
      - [x] The `chr` normalization branch in `run_sample.sh` lacks the primary-chromosome restriction and is effectively
        dead. Recommend: remove it.
        Done (#49).
      - [x] `setup_references.sh` and `setup_prs_references.sh` downloads aren't atomic, and the PRS script uses fixed
        `/tmp/plink2*` paths. Recommend: `.part` files renamed after verification, and `mktemp`.
        Done (#49).
      - [x] `setup_bam_tools.sh` pipes `--help` into `head` under pipefail, so a SIGPIPE can fail a good install.
        Recommend: `sed -n 1,10p`. This needs the owner, who runs the install scripts.
        Done (D-24, DEC-15): the `--help` lines now use `sed -n 1,10p`.
    - **Merged tonight as technical fixes that can change output (for the owner's review):** a malformed Cyrius
      genotype now reads Indeterminate instead of scoring as Poor/Intermediate (#29). PAR genes' chrY CDS no longer
      merge into their chrX coordinates in the coverage audit (#31). A gnomAD null homozygote count keeps the AF
      instead of `api_error` (#31). Step 10 no longer drops SV/phasing rows when inputs and alignment both use `chr`
      names (#28).
13. [ ] **Owner decisions from the second audit round of Steps 04-09 (1 Dec), PRs #34-#36.** Same rules as item 12:
    (xfail) marks a strict `xfail` pin, and each item leads with the recommendation.
    **Decided** (Owner, 2 Dec: "Yes the whole batch", to building the open written recommendations in items 11-14,
    leaving out G10 and everything marked "owner decides" or "owner picks").
    Bullets marked [x] are done; the rest stay open.
    - **Steps 4 and 5 (#35)**
      - [x] With the bcftools pre-filter on, `non_ref_calls` is the total record count, so reference calls count as
        "non-reference genotypes" in the Step 5 summary. (xfail) Recommend: count non-ref calls separately, or drop
        the figure in pre-filter mode.
        Done (#47): the figure is dropped in pre-filter mode.
      - [x] A `1/2` genotype at an unsplit site is classed `HOM_ALT` (latent: inputs are split). (xfail) Recommend: `HET`
        per ALT, flagged, alongside item 11's allele-balance fix.
        Done (#47).
      - [x] Step 5's LoF scan accepts a call with no `GQ`; Step 4 scores it below 20. Recommend: align them; the owner
        picks which way.
        Done (D-24, DEC-4): Step 5 follows Step 4's GQ rule (`gq_below_min`).
      - [x] Section 2b's subtitle says frameshift, stop-gained or canonical splice, but the filter keeps any VEP `HIGH`
        impact. Recommend: reword it to "VEP HIGH-impact (e.g. ...)".
        Done (#47).
      - [x] A conflicting-P/LP variant can also appear in 2b. Recommend: exclude it from the LoF scan.
        Done (#47).
    - **Steps 7 and 8 (#36)**
      - [ ] The couple plain summary labels a gene "Cleared" from 0 rare variants and 0 SVs, even when the partner's
        >=10x PASS coverage is low. (xfail) Recommend: "not cleared: low coverage" below a cutoff the owner picks.
        Still open after the 1 Dec approval: it waits for the owner to pick the cutoff.
      - [x] With BAM results for one partner only, the summary says the BAM callers ran "on both", and the shared-SV note
        says all have been audited. (xfail) Recommend: name the partner whose BAM was checked.
        Done (#47).
      - [x] Sex QC with no non-PAR chrX calls infers `M`. (xfail) Recommend: `UNKNOWN`.
        Done (#47).
      - [x] Step 7: a gVCF variant record with a different ALT, or a deletion spanning the marker, counts as reference
        coverage (`REF_CONFIRMED`). (xfail) Recommend: count only reference blocks as REF.
        Done (#47).
      - [x] `run_sample.sh` runs Step 7 before Step 10, so the medication card uses the previous run's Cyrius, T1K and
        UGT1A1 results, and none on a first run. Recommend: re-render the card after Step 10.
        Done (#49): Step 10 re-renders the card even when no caller gave a result.
      - [x] Step 8 skips a carrier gene with no GENCODE CDS entry silently. Recommend: a "not checked" row.
        Done (#47).
      - [ ] Step 8 shows a male X-linked P/LP hit only if the gene is AD or ACMG, and lists AD or X-linked genes carried
        by both partners under "Shared AR (25%)". Owner decides.
      - [ ] Step 8 still crashes when a gene's contig is missing from a partner's VCF header. This was left on purpose,
        because catching it would now print a misleading "Cleared" row. Settle it with the "Cleared" item.
    - **Step 9 and docs (#34)**
      - [x] A stale `ref_distributions.json` is reused after the reference panel is rebuilt. Recommend: store a build
        hash and rebuild on mismatch.
        Done (#48). The owner rebuilds with `bash scripts/setup_prs_references.sh`.
      - [x] Ancestry markers with an NA frequency are clamped to 0.005. Recommend: drop them.
        Done (#48).
      - [x] With zero informative markers, no header is written and a later read crashes. Recommend: always write the
        header.
        Done (#48).
      - [x] `docs/wgs_blind_spots.md` quotes DP 15-20 where the pipeline uses 10x. Owner decides which the doc states.
        Done (D-24, DEC-16; W-34): the doc states >= 10x PASS, as the code does.
      - [ ] Minor: the ALL population includes samples with no superpopulation, and the docstring quotes both ~1,500 and
        ~1,000 markers.
    - **Merged as technical fixes that can change output (for the owner's review):**
      - ClinVar significances joined with `|` no longer break the variant tables in the Step 5 `.md` and PDF (#35).
      - Step 5 skips genes on contigs missing from the VCF index instead of crashing (#35).
      - Step 7 tables show `.` instead of `nan` for blank cells, and the Step 7 coverage audit reports a gene on a
        missing contig as 100% no-call instead of crashing (#36).
      - Couple report section 7 prints marker depth as whole numbers and `-` (#36).
      - Step 9 now stops on an unindexed VCF or a plink2 error instead of continuing (#34).
14. [ ] **Owner decisions from the second audit pass of Steps 03, 10, 11 and 13 (1 Dec), PRs #38-#40.** Same rules
    as item 12.
    **Decided** (Owner, 2 Dec: "Yes the whole batch", to building the open written recommendations in items 11-14,
    leaving out G10 and everything marked "owner decides" or "owner picks").
    Bullets marked [x] are done; the rest stay open.
    - **Steps 3 and 11 (#38)**
      - [x] If the sample's own BAM check crashes (a bcftools error, a missing `.bai`, an unreadable reference),
        Step 3 writes nothing, so the previous `sample_identity_qc.json`, possibly a PASS, stays and Steps 7, 11 and
        13 keep using BAM results. (xfail) Recommend: catch the error, write FAIL with `bam_check.status: ERROR`,
        exit 1. **Decided** (Owner, 1 Dec: "I approve all the recommendations from the decisions for owner.")
        Done as recommended; the next run re-checks instead of reusing the error.
      - [x] After an identity QC failure, Step 11's UGT1A1 note reads "no BAM TA-repeat count (Step 10 not run)" even
        when Step 10 ran. Recommend: "BAM results withheld: sample identity QC failed".
        Done (#46).
    - **Step 10 (#39)**
      - [x] `bam_repeat_expansions.tsv` and `bam_sv_verification.tsv` are written only when they have rows and are
        never removed, so last run's file can sit beside a report saying "Unavailable". (xfail) Recommend: handle
        them like `hla_disease_associations.tsv` in item 12 (header-only file or delete when there are no rows).
        Done (#45).
      - [x] Phasing crashes on a contig the alignment lacks (for example `chrM` against a BAM that names it `MT`).
        (xfail) Recommend: keep the row with a verdict such as `CONTIG_NOT_IN_ALIGNMENT` (owner picks the wording),
        and map `M`/`MT` to the alignment's name.
        The `M`/`MT` mapping is done (#45). Verdict `CONTIG_NOT_IN_ALIGNMENT` (D-24, DEC-10) is built, so a missing
        contig keeps its row.
      - [x] Step 10 now deletes the temporary `t1k/t1k_input.bam` it extracts from a CRAM once T1K has run (it
        holds every unmapped read and is rebuilt on each T1K run). Owner: say if it should be kept for inspection.
        **Decided** (Owner, 1 Dec: "I approve all the recommendations from the decisions for owner.")
        Keep deleting it; no change.
    - **Merged as technical fixes that can change output (for the owner's review):**
      - Step 3 no longer counts an indel record at a check site as a genotype mismatch, which can slightly lower the
        BAM-vs-VCF discordance (#38).
      - An error while testing the BAM against another sample's VCF is recorded as `NOT_CHECKED` instead of crashing
        and leaving the old QC file (#38).
      - ExpansionHunter re-runs when its cached output was made with a different sex than `samples.tsv` gives, so
        FMR1 and AR are genotyped with the right sex (#39). Its console notice names no sex value (#40).
      - A caller (ExpansionHunter, SMNCopyNumberCaller, Cyrius, T1K) that fails but leaves an output file no longer
        has that file reused as a good result on the next run. The file is renamed to `<name>.failed` (#39).
15. [x] **G7: merge Dependabot #12 (setup-uv 7.6.0 to 10.4.0).** Squash-merged 2 Dec 2026 as c27a419. The release
    notes for 8, 9 and 10 break nothing in `ci.yml`, and CI passed on the PR and on `main`. The owner waived the rail
    audit for this PR.
16. [x] **Owner questions from the approved batch (2 Dec), PRs #44-#49.** The recommendation leads each item.
    **Decided** (Owner, 3 Dec: "Approve all recommendations"). Done (#51): the SMN texts stay, the new marker status is
    `DIFFERENT_ALT`, and Step 8's APOE line follows the same low-depth rule as Step 7's.
    - Give genes without an "Indeterminate" row (VKORC1, CYP4F2, NUDT15, CYP3A5, CYP2B6, BCHE, UGT1A1 and the CYP2D6
      `*4` fallback) one: a low-coverage no-call now leaves the gene off the medication card. This is new wording.
    - Treat a `REF_LOW_DP` APOE marker as no call in Step 7's diplotype: it still reads `0/0 (REF)`, so low coverage
      can read as e3.
    - Name a status for a marker where the sample carries a different ALT. It now reads `NOT_COVERED` (#47), the
      closest existing one.
    - Keep or reword two SMN texts that go beyond the written recommendation (#45): "silent 2+0 SNP not reported", and
      showing the SNP's copy number at SMN1 CN >= 3.
    - Say in the couple summary that a partner without BAM results still needs the *FMR1* and *SMN1* tests. Its
      "still require a clinical panel" list is written for two checked partners.
    - Mark Step 13 rows that went missing because of an identity failure or a failed Step 11. The "what changed"
      report lists them as "removed" for that run.
    - Say in Steps 8 and 13 when a sample's run failed (#49). Only the console does, and its reports may be from an
      earlier run.
17. [x] **Owner questions from #51 (3 Dec).**
    - [x] List BCHE as an alert when the A-variant is present in two copies, even with the K-variant marker uncalled.
      **Decided** (Owner, 3 Dec: "Yes to #2"). Done (#52).
    - [x] The couple reports' FMR1/SMN1 note (#51) names the partner without BAM results whatever their sex; the no-BAM
      text recommends FMR1 for the female partner only. Recommend: FMR1 for the female partner only, SMN1 for either.
      The owner approved the other question and left this one open. **Decided** (Owner, 12 Dec: D-7c). Done (#86).
18. [ ] **Follow-ups from the 12 Dec improvement push.**
    - [x] Step 10 still reads Step 4's compound-het TSV for its phasing check, so pairs that Step 5 later drops (common
      at BA1, or artifact-flagged) still get an extra phasing check there (after W-09, #71).
      Done (PR #126): Step 10 pairs only hets Step 5 still flags; Step 4's file is the fallback without Step 5.
    - [x] SV overlap uses GENCODE CDS bounds only (W-12, #73), so an SV that touches only a UTR is missed. A GTF loader
      for full gene bounds would close it. Done (PR #128).
    - [x] Step 7 still stops when a gene's contig is missing from a file; Step 8 now shows "Not checked" instead
      (W-17, #74).
      Already true: Step 7 keeps going (#36 coverage audit, #47 markers); it reads such a gene as 100% no-call.
    - [x] The PharmCAT input withholds non-PASS records as no-calls (W-04, #62), but its stats don't count how many
      were withheld. Done (PR #124).
    - [ ] Snapshot side effects for the next "what changed" report: single-het recessive ACMG loss-of-function variants
      (now reported as carrier candidates, W-08) will show once as removed, and VUS sub-tier variants (canonicalised
      to VUS, W-22) once as new. Expected, not a fault.
    - [ ] PDF page numbers ("Page N of M", W-16, #76) are untested in a real browser PDF. The owner checks one PDF
      after the next run.
    - [ ] CodeQL alert #11 (from #65) is accepted as a false positive. The owner dismisses it in GitHub's
      code-scanning UI (agents can't).
19. [ ] **Owner decisions, 12 Dec 2026.** The owner approved every recommendation of the 12-15 Dec improvement plan
    ("Write a prompt for me to pick this up in a fresh session ... Include that I have approved all your
    recommendations"), so D-1..D-25 stand as recommended. Still to build, with the decision:
    - F-01 CYP2D6 activity values follow CPIC's current table. F-02 CPIC card updates.
    - F-03 a note on where a heterozygous variant sits in AD/AR genes. F-04 couple summary wording.
    - F-05 the "Cleared" coverage cutoff, and the hemizygous chrX rule. F-06 Step 8 lists.
    - F-07 repeat labels. F-08 card PharmCAT-only genes, legend and header. F-09 *APOE* context line.
    - F-10 loss-of-function mechanism filter. F-11 DQ2.5 in trans. F-12 T1K secondary alleles.
    - F-13 same-day `.prev`, a VUS note, Step 10 in the snapshot. F-14 front page. F-15 bottom-line blocks.
    - F-16 newer ClinVar risk terms. F-17 low-penetrance variants counted. F-18 popmax groups.
    - F-19 *FGF14* locus (item 10).
    - Step 9 PRS is not part of this push (D-20).
20. [ ] **Owner wording questions from the 12 Dec push.** The recommendation leads each item (Option 1 keeps what was
    merged unless stated).
    - Medication card: when the identity QC fails and there is no BAM at all, HLA rows read "withheld" rather than
      "never typed". Option 1: keep. Option 2: "never typed". Recommend Option 1.
    - Couple screen: marker no-calls read "no call (low quality)" / "no call (low depth)". Option 1: keep. Option 2:
      one "no call" text. Recommend Option 1.
    - Couple screen: "Not fully checked" replaces "Cleared" when VEP couldn't assess some partner calls. Option 1:
      keep. Option 2: keep "Cleared" with a footnote. Recommend Option 1.
    - The annual run's last line lists skipped-by-design steps on most runs (W-15). Option 1: keep. Option 2: list
      only unexpected skips. Recommend Option 2, as a small later fix. Done (PR #127).
    - The section 3 HLA line on the card still suggests running `setup_bam_tools.sh` when BAM results are withheld for
      identity QC. Option 1: leave. Option 2: reword in a later item. Recommend Option 2. Done (PR #124).
21. [x] **Step 8: male chrX hits in the pseudoautosomal regions.** A male partner's chrX ClinVar P/LP hit inside a
    pseudoautosomal region is neither listed by Step 8 nor checked in the partner: the partner check skips chrX, and
    the male X-linked list (F-06, #86) leaves out PAR hits because he is not hemizygous there. A gap from before F-06.
    Done (PR #125): a chrX hit in PAR1/PAR2, from either partner, now enters the section 3 partner check.
22. [x] **Step 12 front page: record step outcomes before Step 12 runs.** `run_sample.sh` writes `run_status.json`
    only when it exits, so Step 12's `00_start_here` page (and `stale_banner`) cannot list the current run's skipped or
    failed steps. Recommendation: record each step's outcome as it finishes, before Step 12. (From F-14, PR #110.)
    Done (PR #127).
23. [ ] **Owner decisions from the 12 Dec stretch round.** The recommendation leads each item.
    - *FGF14* pathogenic threshold. STRipy and D-21 use >=250 (built, F-19, PR #113); STRchive's current curation uses
      intermediate 180-319 and pathogenic >=320. Option 1: keep 250 (matches D-21). Option 2: switch to 320.
      Recommend Option 1. **Decided 12 Dec: Option 1, kept as built.**
    - *APOB* in Step 5's loss-of-function list. ClinGen's haploinsufficiency score 3 for *APOB* reflects
      hypobetalipoproteinemia, while ACMG SF lists *APOB* for familial hypercholesterolaemia, which is not a
      loss-of-function mechanism. Option 1: move *APOB* to the Appendix with a reason. Option 2: keep it in 2b as built
      (F-10, PR #114). Recommend Option 1. **Decided 12 Dec: Option 1, built** (`LOF_MECHANISM_EXCEPTIONS` in
      `scripts/lib/lof_mechanism.py`).
    - popmax is display-only. Every frequency threshold reads the overall gnomAD AF; popmax appears only in Step 5's
      bracket (F-18, PR #112), so a founder-group frequency never marked a variant common. Option 1: no change.
      Option 2: add a popmax-based (grpmax) filtering threshold, which changes calls. Recommend Option 1.
    - A CPIC risk allele that T1K lists only as a secondary call gets tier INCOMPLETE ("Not fully called" on the card)
      (F-12, PR #106). Option 1: keep INCOMPLETE. Option 2: count it as actionable. Option 3: a tier of its own.
      Recommend Option 1. **Decided 12 Dec: Option 1, kept as built.**
    - Report wording questions in PR bodies #101-#117. **Decided 12 Dec:** a borderline repeat inside parentheses in
      the couple report reads `(INTERMEDIATE, borderline)`; every other wording stays as built.
24. [ ] **Owner wording questions from item 21 (PR #125).** Step 8 now checks a chrX hit inside a pseudoautosomal
    region in the partner, like an autosomal hit. The recommendation leads each item.
    - Section 3's intro still reads "For every non-X/MT gene where one partner carries...", which now leaves out the
      PAR genes it checks. Option 1: "For every autosomal or pseudoautosomal gene...". Option 2: keep. Recommend
      Option 1.
    - A female partner's PAR hit is still also listed in section 4a (maternal X-linked), whose caption gives a 50% risk
      to male offspring whatever the father carries; that does not hold at a diploid PAR locus. Option 1: leave PAR
      hits out of 4a, as 4d already does for the male. Option 2: keep them with a footnote. Recommend Option 1.
