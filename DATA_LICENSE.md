# Example wells

`examples/35_9-7.las` and `examples/25_10-9.las` come from the FORCE 2020 dataset (Bormann, P., Aursand, P., Dilib, F., Dischington, P., Manral, S. 2020. DOI [10.5281/zenodo.4351156](https://doi.org/10.5281/zenodo.4351156)), licensed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).

Changes: only the curves the tool needs are kept, values are rounded, and RHOB keeps only samples that passed a quality check. `examples/examples.js` holds the same two files packed for the page.

# Utah FORGE

The three files in `examples/forge/` come from the Utah FORGE project and are licensed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).

- `FORGE_3D_small.sgy`: Miller, J. (2019), Utah FORGE: Seismic Reflection Data, DOI [10.15121/1542059](https://doi.org/10.15121/1542059).
- `FORGE_58-32.las`: Utah FORGE: Well Data for Student Competition, DOI [10.15121/1495406](https://doi.org/10.15121/1495406).
- `FORGE_78B-32.las`: Utah FORGE: Well 78B-32 Daily Drilling Reports and Logs, <https://gdr.openei.org/submissions/1330>.

Changes: the seismic is cut to a small area and to 1,400 ms and stored in 8 bits. The logs keep only the curves Openhole uses, resampled. The top of the granite in 58-32 (1,007 m measured depth) comes from the project's earth model.
