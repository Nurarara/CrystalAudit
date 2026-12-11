# CrystalAudit outreach drafts

## Email to CuspAI

**Subject** — The same crystal, two energy labels: it's the sulfur correction

Hi CuspAI team,

I built CrystalAudit while exploring the data behind materials discovery models. Two widely used benchmarks, MP-20 and MPTS-52, give different formation energies for 101 byte-identical crystal files. Every difference equals the MP2020 sulfur correction, 0.503 eV times the fraction of sulfur atoms. MP-20 applies the sulfide correction to compounds where sulfur is not an anion (sulfites, sulfates, sulfur halides); MPTS-52 does not. All 1,421 shared sulfides agree exactly.

That is a 0.10–0.25 eV/atom offset on those chemistries, and a model trained on one benchmark and tested on the other inherits it silently. CrystalAudit screens all 85,705 rows, ranks them for review, and lets you trace each case to its source in 3D.

I'd be interested in how your team decides which correction convention training labels should follow. I'm a London-based data engineer looking to work on scientific data tooling.

Rounak Thakur
[Open CrystalAudit](https://nurarara.github.io/CrystalAudit/) · [Sulfur analysis](https://github.com/Nurarara/CrystalAudit/blob/main/SULFUR.md)

## CV line

Built CrystalAudit, a Python and JavaScript workbench that screened 85,705 crystal records and traced every cross-benchmark energy discrepancy (101 identical structures) to a misapplied MP2020 sulfur correction; recovered 85 of 143 planted errors within a 5% review budget on a held-out benchmark.

## X post

Two popular crystal benchmarks give different energies for the same 101 crystal files. Every gap is exactly 0.503 eV × the sulfur fraction: one dataset applies a sulfide correction to sulfates and sulfites, the other doesn't. I built CrystalAudit to find things like this. https://nurarara.github.io/CrystalAudit/
