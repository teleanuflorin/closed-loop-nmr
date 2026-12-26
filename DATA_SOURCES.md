# Data from others

| what | files here | source | licence |
|---|---|---|---|
| Peak lists and structures, NMRexp cases | `chefnmr2_ten_cases/cases/NMRexp-*`, `chefnmr2_ten_cases/inputs_and_rankings/`, `viewers/` | NMRexp, https://doi.org/10.5281/zenodo.17296666, through the ChefNMR2 repository | CC BY 4.0, CDLA-Sharing-1.0 for the ChefNMR2 file |
| Same, SpecTeach cases | `case_ethyl_butanoate.json`, `case_specteach190_acetates.json`, `chefnmr2_ten_cases/cases/SpecTeach-190` | Van Bramer and Bastin, https://doi.org/10.6084/m9.figshare.23739492, through the ChefNMR2 repository | CC BY 4.0, CDLA-Sharing-1.0 |
| Same, NMRShiftDB2 cases | `chefnmr2_ten_cases/cases/NMRShiftDB2-*` | nmrshiftdb2, https://nmrshiftdb.nmr.uni-koeln.de | nmrshiftdb2 Database License |
| ¹H shift table and shift model | `real_sample/shift_table_1H.pkl`, `chefnmr2_ten_cases/code/shift_model.txt`, `shift_sigma.txt` | derived from nmrshiftdb2 | nmrshiftdb2 Database License |
| Taxane-004 | `case_taxane004*.json` | McClune et al., https://doi.org/10.1038/s41586-025-09090-z, through the ChefNMR2 repository | CDLA-Sharing-1.0 |
| Candidate structures and votes | `*rank*`, `*screen*`, `chefnmr2_runs/` | made here with ChefNMR2 (code MIT, checkpoints CDLA-Sharing-1.0) | see the ChefNMR2 repository |
| Measured spectra of J-053, AJK-070 and AJK-071 | `j053_realdata/raw/`, `ajk070_realdata/raw*/` | https://doi.org/10.5281/zenodo.24841458 | CC BY 4.0 |

Only the files the scripts need were copied from the last source. Recovered views (`stored-view-*.npy`) and mass spectra were left out.

The nmrshiftdb2 licence is a share-alike database licence. Its text is in `licenses/`. Before making this repository public, check that the shift table and the shift model are offered under it.
The ChefNMR2 checkpoints were trained partly on CC BY-NC data (NPAtlas, NP-MRD), which matters for commercial use.

| Measured spectra of the *Virgilia oroboides* alkaloids | `nmrxiv_virgilia/run/` (one derived row, sessions and logs; the deposited spectra themselves are not stored) | nmrXiv project P124, https://s3.uni-jena.de/nmrxiv-public/archive/ | CC BY-NC 4.0 |
| Ailsa's own answers for those cases | quoted in `nmrxiv_virgilia/README.md` | https://github.com/steinbeck/ailsa-benchmark | CC BY 4.0 |

## What the MIT licence of this repository does and does not cover

The code is under the MIT licence (`LICENSE`). It does not cover the data of others listed above, which keep the licences of this table:

- `real_sample/shift_table_1H.pkl`, `chefnmr2_ten_cases/code/shift_model.txt` and `shift_sigma.txt` are derived from nmrshiftdb2 and stay under the **nmrshiftdb2 Database License**, which is share-alike. Anything derived from them must be offered under the same terms.
- The case files, peak lists and candidate votes carry **CC BY 4.0** or **CDLA-Sharing-1.0** through the ChefNMR2 repository, so they must be attributed and, for CDLA-Sharing, passed on under the same terms.
- The material under `nmrxiv_virgilia/` comes from a **CC BY-NC 4.0** deposit, so that folder is **not for commercial use**.
- The ChefNMR2 checkpoints used to produce the candidate lists were trained partly on CC BY-NC data.

Before this repository is made public, check that these terms are still met and keep this section with it.
