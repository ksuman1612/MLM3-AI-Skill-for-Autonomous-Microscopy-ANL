# build_all selection, seeds 900-909

| task | candidate | gate | passes | score | mean s | winner |
|---|---|---|---|---|---|---|
| tem_autofocus | handin | ok | 10/10 | 0.996 | 1.3 | **yes** |
| tem_autofocus | previous_handin | ok | 10/10 | 0.959 | 12.9 |  |
| tem_autofocus | yuqing_original | ok | 10/10 | 0.921 | 25.7 |  |
| eucentric_height | handin | ok | 10/10 | 0.991 | 2.6 | **yes** |
| eucentric_height | previous_handin | ok | 10/10 | 0.943 | 18.1 |  |
| eucentric_height | yuqing_original | rejected: line 17: import of importlib.util is not allowed; line 17: import of pathlib is not allowed; line 56: __file__ is not al | - | - | - |  |
| center_c2_aperture | handin | ok | 10/10 | 0.991 | 2.8 | **yes** |
| center_c2_aperture | previous_handin | ok | 10/10 | 0.980 | 6.1 |  |
| center_c2_aperture | yuqing_original | ok | 10/10 | 0.944 | 17.8 |  |
| find_particles | handin | ok | 10/10 | 0.896 | 34.7 | **yes** |
| find_particles | previous_handin | ok | 9/10 | 0.860 | 13.9 |  |
| find_particles | yuqing_original | rejected: line 16: import of importlib.util is not allowed; line 17: import of pathlib is not allowed; line 256: __file__ is not a | - | - | - |  |
| raster_count | handin | ok | 10/10 | 0.959 | 13.0 | **yes** |
| raster_count | previous_handin | ok | 10/10 | 0.942 | 18.5 |  |
| raster_count | yuqing_original | ok | same file as handin | - | - |  |

- **tem_autofocus**: handin, same success rate, higher score (0.996 vs 0.959 for previous_handin)
- **eucentric_height**: handin, same success rate, higher score (0.991 vs 0.943 for previous_handin)
- **center_c2_aperture**: handin, same success rate, higher score (0.991 vs 0.980 for previous_handin)
- **find_particles**: handin, highest success rate (1.00 vs 0.90 for previous_handin)
- **raster_count**: handin, same success rate, higher score (0.959 vs 0.942 for previous_handin)
