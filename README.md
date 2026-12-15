# Atypical N-glycosylation in human plasma and trastuzumab

This repository contains Python and R scripts and selected input files for the manuscript *Site-specific glycoproteomics reveals prevalent atypical N-glycosylation in plasma with functional relevance to therapeutic antibodies*.

The folders follow the figure numbers in the manuscript. Each script below links to its source code. The [worked examples](#worked-examples) use files included in this repository. See [additional inputs and helper scripts](#additional-inputs-and-helper-scripts) for the other panels.

## Scripts by figure

### Figure 2 · Distribution and sequence context of N-glycosylation sites

| Panel | Script | Analysis |
| --- | --- | --- |
| 2a | [generate_glycopeptides_left_semicircle.py](Figure2/2a/generate_glycopeptides_left_semicircle.py) | Plots the proportions of typical and atypical intact N-glycopeptides across 12 sample types using the `Glycopeptides` worksheet. |
| 2a | [generate_glycosites_right_semicircle.py](Figure2/2a/generate_glycosites_right_semicircle.py) | Plots the corresponding proportions of N-glycosylation sites using the `Glycosites` worksheet. |
| 2b | [calculate_seqwindow_motifs.py](Figure2/2b/calculate_seqwindow_motifs.py) | Counts motifs in liver and plasma sequence windows, tests enrichment against a human protein sequence background and plots motif frequencies. |
| 2c | [extract_atypical_reverse_motif.py](Figure2/2c/extract_atypical_reverse_motif.py) | Identifies atypical sites matching the reverse motif S/T/C–X–N, where X is any residue except proline, and exports the classifications to Excel. |
| 2c | [plot_reverse_motif_pie.py](Figure2/2c/plot_reverse_motif_pie.py) | Reads the classifications, plots the fraction matching the reverse motif and adds a summary sheet to the output workbook. |
| 2d | [analyze_normal_plasma_site_distances.py](Figure2/2d/analyze_normal_plasma_site_distances.py) | Orders identified sites along each plasma protein and calculates the distance in residues between consecutive sites. Exports pair-level data, summary statistics and plots. |
| 2e | [analyze_485_site_pair_permutation_le21.py](Figure2/2e/analyze_485_site_pair_permutation_le21.py) | Permutes site labels within each protein 10,000 times while keeping observed positions fixed. Compares cumulative distance distributions and counts of pairs separated by ≤21 residues. |
| 2f | [analyze_atypical_associated_candidate_permutation.py](Figure2/2f/analyze_atypical_associated_candidate_permutation.py) | Resamples positions from sequence-defined candidate asparagines 10,000 times, preserving site counts by class within each protein. Compares mean distances and the fraction of closely spaced pairs with the randomized distributions. |
| 2g | [αβ-fold-analysis.R](Figure2/2g/αβ-fold-analysis.R) | Maps atypical sites to predicted α-helices, β-sheets and loops or turns, then estimates enrichment relative to protein sequence backgrounds. |
| 2h | [go_bp_mf_by_type.py](Figure2/2h/go_bp_mf_by_type.py) | Tests Gene Ontology biological process and molecular function enrichment separately for proteins carrying typical or atypical sites. |
| 2i | [plot_typical_atypical_top3_location.py](Figure2/2i/plot_typical_atypical_top3_location.py) | Ranks Gene Ontology cellular component terms by the proportion of annotated proteins in each group and plots the three most frequent terms per group. |
| 2j | [plot_type_domain_odds.py](Figure2/2j/plot_type_domain_odds.py) | Maps sites to InterPro domain boundaries and calculates odds ratios for atypical versus typical sites within each domain. |

For panels 2d–f, an **atypical-associated pair** contains at least one atypical site. A **typical-only pair** contains two typical sites.

### Figure 3e · Glycopeptide spike-in analysis

[plot_glycopeptide_boxplots.py](Figure3/3e/plot_glycopeptide_boxplots.py) compares log₂ intensities for ten glycopeptides between unspiked and spiked samples in `Atypical-v2.xlsx`. It generates box plots and exports two-sided Welch’s *t*-test results with Benjamini–Hochberg correction across the ten comparisons.

### Figure 4 · N-glycopeptide identification and glycan diversity

[glyco_N_qualitative_analysis.R](Figure4/glyco_N_qualitative_analysis.R) summarizes sequence motifs, glycan compositions and site-level diversity. It compares identified sites with UniProt annotations and visualizes glycan relationships using network plots and co-occurrence heat maps.

### Figure 5f · Plasma glycopeptide abundance

[plot_5f_boxplots.py](Figure5/5f/plot_5f_boxplots.py) plots the abundances of two atypical IgG1 N317 glycopeptides (N4H4F1 and N4H3F1) in healthy controls and patients with primary or metastatic hepatocellular carcinoma. It reads normalized abundances and adjusted *P* values directly from `5f.xlsx`.

### Figure 6 · Trastuzumab stability and effector function

The three groups are wild-type trastuzumab (WT) and the N300Q and N318Q variants.

| Panel | Script | Analysis |
| --- | --- | --- |
| 6b | [plot_first_derivative_ratio.py](Figure6/6b-6c/plot_first_derivative_ratio.py) | Plots the first derivative of the fluorescence ratio F350/F330 against temperature and extracts thermal transition temperatures from nanoDSF measurements. |
| 6c | [plot_amplitude_radius.py](Figure6/6b-6c/plot_amplitude_radius.py) | Plots scattering amplitude against hydrodynamic radius for each replicate and magnifies the signal from larger particles. |
| 6d | [plot_adcc_three_mutants_summary.py](Figure6/6d/plot_adcc_three_mutants_summary.py) | Summarizes antibody-dependent cellular cytotoxicity (ADCC) concentration–response curves, half-maximal effective concentrations (EC₅₀) and observed maximal responses. Replicates are technical wells from one assay. |

## Worked examples

Run these commands from the repository root in a Python 3 environment. On Windows, `py -3` can be used in place of `python`.

```sh
python -m pip install numpy pandas scipy matplotlib openpyxl pillow statsmodels
```

### Reproduce the plasma site-spacing analysis in Fig. 2d

```sh
python Figure2/2d/analyze_normal_plasma_site_distances.py --atypical-csv Figure2/2d/Orignal-results/Normal-plasma-NGPs-Atypical.csv --all-txt Figure2/2d/Orignal-results/Normol-plasma-NGP-All.txt --output-dir outputs/adjacent_site_distance
```

The input filenames above match the files in the repository. The script reads the complete identification table and the list of atypical identifications. It uses `GlySpec` to transfer the existing classifications before collapsing repeated observations of each protein site.

The supplied data yield **485 unique sites on 238 proteins** and **247 adjacent pairs**. Check `outputs/adjacent_site_distance/normal_plasma_adjacent_site_distance_summary.csv` against these values.

| Pair category | Pairs | Median distance (residues) |
| --- | ---: | ---: |
| Atypical-associated | 143 | 9 |
| Typical-only | 104 | 90 |

For panels 2e and 2f, pass `outputs/adjacent_site_distance/normal_plasma_Type_Proteins_ProSites_expanded.tsv` to `--input`. Both analyses also require the helper scripts listed below.

### Plot the trastuzumab measurements in Fig. 6b–c

```sh
python Figure6/6b-6c/plot_first_derivative_ratio.py Figure6/6b-6c/First_Derivative_Ratio.xlsx --output-prefix outputs/6b/transitions
python Figure6/6b-6c/plot_amplitude_radius.py Figure6/6b-6c/Amplitude-Radius.xlsx --output outputs/6c/radius
```

Keep the two Python scripts together because the radius plotting script imports the data reader and plotting settings from the thermal transition script.

## Additional inputs and helper scripts

The study used [pGlyco3](https://github.com/pFindStudio/pGlyco3/releases) for intact glycopeptide identification and [pGlycoQuant](https://github.com/BUAALiuLab/pGlycoQuant/releases/tag/pGlycoQuant_202407) for quantification. The scripts here start from processed tables or instrument exports.

Several scripts retain paths from the original analysis. Before running them, check the following requirements. The five linked Python helper modules are included. Keep them in their indicated folders so that the analysis scripts can import them.

| Panel | Requirements |
| --- | --- |
| 2a | Run both scripts from `Figure2/2a` so they can read `Atypical-Statistics-main.xlsx` and write the two halves of the plot together. |
| 2b, 2f, 2g | Supply the study reference FASTA, `Human-H.sapiens-SP-1808.fasta`. Set `BACKGROUND_FASTA` for 2b, pass `--fasta` for 2f and set `structure_fasta` for 2g. |
| 2c | Run the extraction script with `Figure2/2c/Serum-NXSTC-Atypical.xlsx` as its positional input, then run the plotting script on the resulting workbook. |
| 2e, 2f | Panel 2e imports [analyze_site_pair_permutation.py](Figure2/2e/analyze_site_pair_permutation.py) for label permutations. Panel 2f imports [analyze_theoretical_peptide_permutation.py](Figure2/2f/analyze_theoretical_peptide_permutation.py) to construct candidate pools and calculate empirical probabilities. |
| 2g | At the R prompt, enter the working directory. Update the workbook name in `read.xlsx` to `Plasma-NXSTC-Atypical.xlsx` to use the included `Atypical` worksheet. |
| 2h | Keep [go_bp_mf_enrichment_plot.py](Figure2/2h/go_bp_mf_enrichment_plot.py) alongside the main script. Place `Homo sapiens (Human)_20250323B29t7gS1Th.tsv` in the same folder or set `UNIPROT_TSV` in the helper module to the local UniProt GO annotation table. |
| 2i | Set `INPUT_XLSX` to `expanded_485_sites_protein_location_matched.xlsx` with a `Protein Matches` sheet containing localization annotations. |
| 2j | The [plot_domain_glycan_odds.py](Figure2/2j/plot_domain_glycan_odds.py) module reads InterPro domain annotations. For the original cached annotations, place `interpro_domain_locations.csv` and `interpro_queried_accessions.txt` alongside the module. Point `INPUT_CSV` to the local `expanded_485_sites_validated.csv`. |
| 3e, 5f | Set `SOURCE` to the local workbook in the corresponding panel folder. The plotting scripts use Arial. |
| 4 | Supply the pGlyco3 and pGlycoQuant results, protein FASTA files, normalized protein–site–glycan table and `uniprot_Glycoprotein.tab`. Check the input filenames at the start of each analysis section. |
| 6d | The four-parameter logistic fit uses [render_ec50_4pl_wt_n300q_n318q_cn.py](Figure6/6d/render_ec50_4pl_wt_n300q_n318q_cn.py). Supply the well-level, curve-fit, endpoint and pairwise comparison tables in `Figure6/results_adcc_20260623/`. The included `source_curve_mean_sd.csv` contains only the curve summary. |

Both R scripts list their dependencies in `metr_pkgs` and call `install_packages()` on startup. Review the package list and install `BiocManager` before running either script in an interactive R session.
