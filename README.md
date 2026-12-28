# NatActome: an integrated natural product bioactivity database for drug discovery

[**Database**](http://np2drug.com/natactome/) | [**Data download**](http://np2drug.com/natactome/download/)

## Overview

**NatActome** is an activity-centered natural product (NP) database designed to support systematic bioactivity exploration, computational activity modeling, and mechanism-oriented drug discovery. It integrates experimentally reported bioactivity information from 16 public database resources and more than 4,000 publications, linking standardized chemical structures with biological sources, targets, quantitative activity measurements, and transcriptomic perturbation profiles.

<p align="center">
  <img src="assets/graphical-abstract.webp" alt="NatActome graphical abstract showing data integration, database content, computational tools, and applications" width="900">
</p>

## Database at a glance

| Data type | Coverage |
| --- | ---: |
| Natural products | 224,351 |
| Source taxa | 57,824 |
| Target entities | 12,019 |
| Standardized bioactivity records | 2.75 million |
| NP–bioactivity associations | 325,435 |
| NP–target associations | 812,826 |
| NPs with standardized bioactivity annotations | 72,121 |
| Transcriptomic perturbation profiles | 20,395 |
| NPs with transcriptomic perturbation profiles | 5,044 |

## Key features

- **Integrated natural product annotations:** standardized chemical structures, physicochemical properties, chemical and biosynthetic classifications, source taxonomy, and experimental bioactivity and target information, with source provenance retained.
- **Multidimensional search:** global, identifier-based, advanced, and structure-based searches, including molecular similarity searches and interactive browsing.
- **Bioactivity benchmark datasets:** target-resolved quantitative measurements and threshold-based activity labels for reproducible computational modeling.
- **Biosynthetic and taxonomic analyses:** characterization of the distribution and enrichment of documented bioactivities across natural product classes and source taxa.
- **Transcriptomic perturbation analysis:** differential gene expression, functional enrichment, pathway analysis, and transcription factor enrichment for exploring potential mechanisms of action.
- **Phenotype matching (Zhangscore):** comparison of user-provided gene signatures with NP-induced transcriptional responses.
- **Target prediction:** DeepDTAGen for compound–protein binding affinity prediction and BACPI for small molecule–human protein interaction prediction.
- **NPchat:** an LLM-assisted natural-language interface connected to structured retrieval workflows for natural products, targets, source taxa, and bioactivities.

## Bioactivity benchmark dataset

The benchmark comprises **366,122 unique NP–bioactivity–target associations** across ten representative bioactivity categories:

| | |
| --- | --- |
| Cytotoxicity | Antibacterial |
| Antitumor | Agonist |
| Antifungal | Antiviral |
| Antiinflammatory | Antiproliferative |
| Antimalarial | Antioxidant |

The benchmark contains 353,985 concentration-based and 12,145 percentage-based measurement groups. Measurements are organized by NP, bioactivity category, and target without pooling distinct targets.

For threshold-based classification:

| Measurement type | Positive | Negative | Uncertain |
| --- | --- | --- | --- |
| Concentration-based | ≤ 10 μM | > 50 μM | > 10 to ≤ 50 μM |
| Percentage-based (inhibition or scavenging) | > 50% | ≤ 50% | — |

Inequality-qualified measurements are assigned determinate labels only when their admissible ranges unambiguously satisfy the corresponding criteria. At the NP level, at least one positive target supports a positive label, whereas a negative label requires all evaluated targets to be negative. Uncertain associations without positive evidence are excluded from the binary classification dataset.

## Data access

NatActome is freely accessible at [http://np2drug.com/natactome/](http://np2drug.com/natactome/).

The [download portal](http://np2drug.com/natactome/download/) provides bulk data and activity-specific benchmark subsets for downstream statistical analysis, cheminformatics, and machine learning. Available data include:

- Molecular structures and compound properties
- Source taxa and taxonomic annotations
- Target entities and NP–target associations
- Curated bioactivity annotations and quantitative measurements
- Bioactivity benchmark datasets
- Transcriptomic differential expression profiles

Data are available in formats including SDF, TSV, and compressed files (GZ). Original source identifiers are retained where available to support provenance and traceability.

## Research applications

- Natural product bioactivity prediction and quantitative modeling
- Bioactive compound prioritization and virtual screening
- Source- and chemical-class-guided natural product discovery
- Transcriptomic signature matching and mechanistic hypothesis generation
- Molecular target exploration and drug discovery

Bioactivity enrichment patterns reflect available experimental evidence and historical research coverage rather than intrinsic pharmacological propensities. Computational predictions and transcriptomic associations should be interpreted as hypotheses requiring appropriate experimental validation.

## Citation

If you use NatActome in your research, please cite the associated manuscript:

> Yu, Y.; Liu, L.-P.; Li, X.-Y.; Cao, J.-H.; Long, L.-P.; Fan, X.-Y.; Shi, S.-J.; Qi, X.-Y.; Chen, S.-M.; Kang, J.-J.; Liu, Y.; Li, S.-H. NatActome: an integrated natural product bioactivity database for drug discovery. Manuscript.

## Contact

For scientific inquiries, data-related questions, or feedback, please contact:

- **Juan-Juan Kang** — kangjuanjuan@cdutcm.edu.cn
- **Yan Liu** — liuyan@cdutcm.edu.cn
- **Sheng-Hong Li** — shli@mail.kib.ac.cn

## Acknowledgements

We gratefully acknowledge the developers and curators of the public databases and scientific resources integrated into NatActome.
