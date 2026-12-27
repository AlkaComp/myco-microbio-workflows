# myco-microbio-workflows

Reproducible R and RStudio workflows for data cleaning, assumption diagnostics, inferential statistics, and publication-ready figure generation in mycology, post-harvest pathology, and food and environmental microbiology.

## Scope

Designed for graduate and undergraduate life-science researchers working with routine experimental and screening datasets, including:

- Post-harvest fungal lesion susceptibility trials
- In vitro antifungal assays (essential oils and plant extracts)
- Microbial and coliform load counts (CFU quantification)
- Mycotoxin and HPLC screening tables (including below-LOD handling)

## Repository Structure

- `R/`: Parameterized analysis scripts starting with factorial ANOVA and Tukey HSD diagnostics
- `data/`: Anonymized or synthetic CSV templates demonstrating expected column schemas
- `output/`: Generated summary tables (CSV) and high-resolution figures (PNG)

## Quick Start

1. Open the repository folder in RStudio.
2. Install `ggplot2` if needed:

   ```r
   install.packages("ggplot2")
   ```

3. Run the starter workflow from the project root:

   ```r
   source("R/01_factorial_anova_template.R")
   ```

4. Inspect outputs in `output/tables/tukey_results.csv` and `output/figures/lesion_area_summary.png`.

## Planned Modules

- Non-parametric comparisons (Mann-Whitney U test, Spearman rank correlation)
- Categorical association testing (Fisher's exact test)
- Multivariate analysis (MANOVA) and regression templates
- Standardized `ggplot2` publication themes (serif / Times New Roman ready)

## Data Privacy

All files inside `data/` are synthetic examples. Keep real or unpublished datasets in `data/private/`, which is excluded via `.gitignore`.

## Author

Albert Agyekum (`AlkaComp`) — Department of Theoretical and Applied Biology, Kwame Nkrumah University of Science and Technology (KNUST), Kumasi, Ghana.

## License

Released under the MIT License. See `LICENSE` for details.