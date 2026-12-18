# Phase 3 summary (REAL RUN)

Specs: 478; errors: 0

## Primary strata classes (N0)
|                                            |   DECLINE |   INCONCLUSIVE |   REVERSE |
|:-------------------------------------------|----------:|---------------:|----------:|
| ('blood', '10x3')                          |         2 |             15 |         0 |
| ('blood', '10x5')                          |         0 |             20 |         2 |
| ('breast', '10x3')                         |         0 |              3 |         0 |
| ('cortex of kidney', '10x3')               |         0 |              3 |         0 |
| ('dorsolateral prefrontal cortex', '10x3') |         0 |              3 |         0 |
| ('kidney', '10x3')                         |         0 |              4 |         0 |
| ('lung', '10x3')                           |         0 |              3 |         0 |
| ('lung parenchyma', '10x5')                |         0 |              5 |         0 |
| ('middle temporal gyrus', '10x3')          |         0 |              2 |         0 |
| ('peripheral region of retina', '10x3')    |         0 |              2 |         0 |
| ('respiratory airway', '10x3')             |         0 |              2 |         0 |

Null calibration (one fixed age permutation): DECLINE+REVERSE share = 0.000 (must be <= 0.10)

## Closure (Module 2)
| N0_class     |   sum |   size |
|:-------------|------:|-------:|
| DECLINE      |     1 |      2 |
| INCONCLUSIVE |     0 |     62 |
| REVERSE      |     0 |      2 |

## Mechanism (Module 3) among DECLINE strata
| mechanism          |   count |
|:-------------------|--------:|
| MATURE/3UTR-DRIVEN |       1 |
| MIXED              |       1 |

P2 sex check (signed t > 4, amendment A2): 63 / 63

## Tissue median rho (joint donor bootstrap)
| tissue                         | platform   |   n_strata |   median_rho |         lo |         hi |
|:-------------------------------|:-----------|-----------:|-------------:|-----------:|-----------:|
| blood                          | 10x3       |         17 |   -0.0283975 | -0.0608045 | 0.00409539 |
| blood                          | 10x5       |         22 |    0.178321  |  0.0740365 | 0.211466   |
| breast                         | 10x3       |          3 |    0.0202364 | -0.138874  | 0.127152   |
| cortex of kidney               | 10x3       |          3 |    0.106483  | -0.0509878 | 0.241604   |
| dorsolateral prefrontal cortex | 10x3       |          3 |    0.162018  | -0.262044  | 0.29743    |
| kidney                         | 10x3       |          4 |    0.297695  | -0.0964798 | 0.433215   |
| lung                           | 10x3       |          3 |    0.154907  | -0.131875  | 0.335226   |
| lung parenchyma                | 10x5       |          5 |    0.0155214 | -0.137788  | 0.230484   |
| middle temporal gyrus          | 10x3       |          2 |    0.177026  | -0.349084  | 0.280178   |
| peripheral region of retina    | 10x3       |          2 |    0.260894  | -0.23469   | 0.446655   |
| respiratory airway             | 10x3       |          2 |   -0.203108  | -0.503478  | 0.260619   |

## Module 1 platform-and-cohort contrast (blood)
| label           |   rho_10x3 |   rho_10x5 |   delta |     lo |    hi |   S3_delta |   S3_lo |   S3_hi |   S4_delta |   S4_lo |   S4_hi |
|:----------------|-----------:|-----------:|--------:|-------:|------:|-----------:|--------:|--------:|-----------:|--------:|--------:|
| b memory        |     -0.017 |      0.218 |   0.235 |  0.091 | 0.29  |      0.239 |   0.091 |   0.289 |      0.228 |   0.09  |   0.269 |
| b naive         |     -0.011 |      0.272 |   0.283 |  0.133 | 0.315 |      0.283 |   0.13  |   0.319 |      0.279 |   0.129 |   0.29  |
| cd14 mono       |     -0.207 |      0.172 |   0.379 |  0.242 | 0.397 |      0.307 |   0.171 |   0.336 |      0.333 |   0.19  |   0.343 |
| cd16 mono       |     -0.106 |      0.12  |   0.225 |  0.07  | 0.274 |      0.2   |   0.046 |   0.26  |      0.195 |   0.05  |   0.236 |
| cd4 naive       |     -0.1   |      0.148 |   0.249 |  0.131 | 0.314 |      0.25  |   0.126 |   0.317 |      0.258 |   0.129 |   0.303 |
| cd4 tcm         |     -0.071 |      0.195 |   0.267 |  0.133 | 0.332 |      0.245 |   0.103 |   0.313 |      0.293 |   0.148 |   0.345 |
| cd4 tem         |     -0.01  |      0.069 |   0.079 | -0.054 | 0.158 |      0.099 |  -0.046 |   0.174 |      0.097 |  -0.022 |   0.165 |
| cd4 th1/th17 em |     -0.035 |      0.211 |   0.246 |  0.093 | 0.286 |      0.155 |   0.016 |   0.226 |      0.223 |   0.086 |   0.255 |
| cd8 naive       |     -0.225 |      0.197 |   0.422 |  0.259 | 0.451 |      0.416 |   0.251 |   0.445 |      0.276 |   0.133 |   0.299 |
| cd8 tcm         |     -0.022 |      0.203 |   0.226 |  0.079 | 0.288 |      0.182 |   0.036 |   0.26  |      0.226 |   0.086 |   0.267 |
| cd8 tem         |      0.017 |      0.185 |   0.167 |  0.029 | 0.244 |      0.173 |   0.023 |   0.244 |      0.252 |   0.112 |   0.29  |
| mait            |     -0.061 |      0.219 |   0.28  |  0.117 | 0.332 |      0.263 |   0.102 |   0.318 |      0.233 |   0.086 |   0.288 |
| nk              |      0.076 |      0.225 |   0.149 |  0.036 | 0.227 |      0.184 |   0.065 |   0.264 |      0.256 |   0.121 |   0.302 |
| t cd4           |     -0.043 |      0.239 |   0.282 |  0.116 | 0.325 |      0.251 |   0.087 |   0.299 |      0.271 |   0.114 |   0.306 |
| t cd8           |     -0.028 |      0.107 |   0.135 |  0.007 | 0.212 |      0.072 |  -0.05  |   0.169 |      0.16  |   0.031 |   0.213 |
| tgd             |      0     |      0.127 |   0.127 |  0.011 | 0.212 |      0.166 |   0.04  |   0.237 |      0.16  |   0.039 |   0.215 |
| treg            |      0.001 |      0.287 |   0.286 |  0.151 | 0.314 |      0.304 |   0.16  |   0.331 |      0.315 |   0.162 |   0.323 |

Platform effect called: True

## Neuron vs glial
| tissue                         |   neuron |   glial |   diff_lo |   diff_hi |
|:-------------------------------|---------:|--------:|----------:|----------:|
| dorsolateral prefrontal cortex |    0.297 |   0.162 |    -0.097 |     0.26  |
| middle temporal gyrus          |    0.325 |   0.03  |     0.06  |     0.589 |
| peripheral region of retina    |    0.298 |   0.224 |    -0.399 |     0.292 |

## GTEx waterfall
| tissue                                    | brain   |   n |     W1 |     W2 |   frac_W2 |   frac_W2_lo |   frac_W2_hi |     W3 |   frac_W3 |   frac_W3_lo |   frac_W3_hi | P3_SMRIN_L_excl0   | P3_SMRIN_U_excl0   | P3_SMTSISCH_L_excl0   | P3_SMTSISCH_U_excl0   | P3_SM3PBMN_L_excl0   | P3_SM3PBMN_U_excl0   |      W4 |   frac_W4 |   frac_W4_lo |   frac_W4_hi |      W5 |   frac_W5 |   frac_W5_lo |   frac_W5_hi |
|:------------------------------------------|:--------|----:|-------:|-------:|----------:|-------------:|-------------:|-------:|----------:|-------------:|-------------:|:-------------------|:-------------------|:----------------------|:----------------------|:---------------------|:---------------------|--------:|----------:|-------------:|-------------:|--------:|----------:|-------------:|-------------:|
| Artery - Coronary                         | False   | 231 |  0.104 |  0.164 |    -0.571 |       -6.049 |        2.688 |  0.149 |    -0.428 |       -5.154 |        2.876 | True               | True               | False                 | False                 | True                 | True                 | nan     |   nan     |      nan     |      nan     | nan     |   nan     |      nan     |      nan     |
| Adrenal Gland                             | False   | 252 | -0.065 |  0.029 |     1.447 |       -7.633 |       12.438 |  0.038 |     1.594 |       -6.774 |       12.505 | True               | True               | False                 | False                 | True                 | True                 | nan     |   nan     |      nan     |      nan     | nan     |   nan     |      nan     |      nan     |
| Brain - Amygdala                          | True    | 131 |  0.002 | -0.005 |     3.048 |       -3.084 |        5.311 |  0.048 |   -20.044 |      -12.777 |       14.398 | True               | True               | False                 | False                 | True                 | True                 |   0.083 |   -35.488 |      -25.561 |       19.972 |   0.147 |   -63.547 |      -41.413 |       32.448 |
| Brain - Anterior cingulate cortex (BA24)  | True    | 170 | -0.077 | -0.073 |     0.059 |       -2.416 |        3.325 | -0.074 |     0.045 |       -3.677 |        3.926 | True               | True               | False                 | False                 | True                 | True                 |  -0.036 |     0.538 |       -6.391 |        8.364 |   0.022 |     1.279 |      -13.719 |       16.289 |
| Brain - Cerebellar Hemisphere             | True    | 214 | -0.257 | -0.13  |     0.496 |        0.119 |        1.784 | -0.095 |     0.633 |        0.1   |        2.276 | True               | True               | False                 | False                 | True                 | True                 |  -0.166 |     0.357 |       -0.236 |        2.011 |  -0.126 |     0.511 |       -0.19  |        2.163 |
| Artery - Aorta                            | False   | 413 | -0.055 | -0.07  |    -0.275 |       -2.368 |        1.53  | -0.082 |    -0.487 |       -4.95  |        2.98  | True               | True               | False                 | True                  | True                 | True                 | nan     |   nan     |      nan     |      nan     | nan     |   nan     |      nan     |      nan     |
| Brain - Caudate (basal ganglia)           | True    | 238 | -0.096 | -0.069 |     0.277 |       -2.646 |        5.299 |  0.02  |     1.213 |       -6.089 |       14.46  | True               | True               | False                 | False                 | True                 | True                 |   0.025 |     1.261 |       -8.012 |       15.131 |   0.021 |     1.218 |       -8.515 |       16.209 |
| Artery - Tibial                           | False   | 618 | -0.02  | -0.033 |    -0.646 |       -7.045 |        7.627 | -0.053 |    -1.687 |      -14.902 |       12.062 | True               | True               | True                  | False                 | False                | False                | nan     |   nan     |      nan     |      nan     | nan     |   nan     |      nan     |      nan     |
| Adipose - Visceral (Omentum)              | False   | 524 |  0.123 |  0.102 |     0.172 |       -0.132 |        1.074 |  0.078 |     0.369 |       -0.173 |        1.967 | True               | False              | False                 | False                 | True                 | True                 |   0.065 |     0.469 |       -0.233 |        2.073 |   0.065 |     0.472 |       -0.203 |        1.751 |
| Adipose - Subcutaneous                    | False   | 632 |  0.06  |  0.007 |     0.878 |       -6.777 |       10.609 | -0.033 |     1.552 |       -9.411 |       16.819 | False              | False              | True                  | False                 | True                 | True                 |  -0.272 |     5.51  |      -30.458 |       40.211 |  -0.213 |     4.529 |      -24.57  |       31.146 |
| Brain - Cerebellum                        | True    | 238 | -0.196 | -0.172 |     0.124 |       -0.146 |        0.905 | -0.175 |     0.108 |       -0.349 |        1.237 | True               | True               | False                 | False                 | False                | False                |  -0.19  |     0.032 |       -0.639 |        1.262 |  -0.172 |     0.12  |       -0.571 |        1.173 |
| Brain - Cortex                            | True    | 244 | -0.176 | -0.183 |    -0.039 |       -0.206 |        0.192 | -0.167 |     0.054 |       -0.265 |        0.956 | True               | True               | False                 | False                 | False                | False                |  -0.199 |    -0.129 |       -0.614 |        0.958 |  -0.234 |    -0.328 |       -0.765 |        0.811 |
| Brain - Frontal Cortex (BA9)              | True    | 195 | -0.195 | -0.191 |     0.019 |       -0.452 |        0.273 | -0.196 |    -0.005 |       -0.457 |        0.71  | True               | True               | False                 | False                 | True                 | True                 |  -0.302 |    -0.55  |       -1.229 |        0.817 |  -0.226 |    -0.159 |       -0.78  |        1.388 |
| Brain - Hippocampus                       | True    | 181 | -0.015 |  0.002 |     1.162 |       -9.033 |        5.668 |  0.042 |     3.727 |      -24.142 |       19.206 | True               | True               | False                 | False                 | True                 | True                 |   0.102 |     7.626 |      -50.172 |       34.709 |   0.164 |    11.629 |      -62.937 |       46.286 |
| Brain - Hypothalamus                      | True    | 184 | -0.229 | -0.211 |     0.079 |       -0.04  |        0.378 | -0.195 |     0.149 |       -0.071 |        0.703 | True               | True               | False                 | False                 | True                 | True                 |  -0.239 |    -0.045 |       -0.461 |        0.729 |  -0.211 |     0.077 |       -0.293 |        1.338 |
| Brain - Putamen (basal ganglia)           | True    | 196 | -0.263 | -0.168 |     0.364 |       -0.005 |        1.369 | -0.119 |     0.548 |        0.06  |        1.809 | True               | True               | False                 | False                 | True                 | True                 |  -0.163 |     0.383 |       -0.13  |        1.566 |  -0.195 |     0.259 |       -0.271 |        1.471 |
| Brain - Nucleus accumbens (basal ganglia) | True    | 225 | -0.327 | -0.227 |     0.305 |        0.067 |        0.921 | -0.147 |     0.551 |        0.201 |        1.224 | True               | True               | False                 | False                 | True                 | True                 |  -0.18  |     0.448 |        0.103 |        1.138 |  -0.113 |     0.655 |        0.239 |        1.425 |
| Brain - Spinal cord (cervical c-1)        | True    | 151 | -0.248 | -0.131 |     0.472 |       -0.248 |        1.676 | -0.075 |     0.698 |       -0.362 |        2.653 | True               | True               | False                 | False                 | True                 | True                 |  -0.028 |     0.887 |       -0.184 |        3.87  |  -0.055 |     0.777 |       -0.482 |        2.64  |
| Brain - Substantia nigra                  | True    | 135 | -0.159 | -0.156 |     0.021 |       -0.43  |        0.665 | -0.212 |    -0.335 |       -0.92  |        1.62  | True               | False              | False                 | False                 | True                 | True                 |  -0.189 |    -0.191 |       -0.923 |        2.759 |  -0.112 |     0.296 |       -0.577 |        5.335 |
| Breast - Mammary Tissue                   | False   | 444 |  0.173 |  0.171 |     0.011 |       -0.214 |        0.86  |  0.161 |     0.069 |       -0.325 |        1.129 | False              | False              | False                 | False                 | False                | False                |  -0.055 |     1.32  |        0.683 |        2.278 |  -0.071 |     1.41  |        0.759 |        2.429 |
| Esophagus - Gastroesophageal Junction     | False   | 359 |  0.002 |  0.115 |   -63.977 |      -42.116 |       44.206 |  0.089 |   -49.165 |      -32.325 |       35.912 | True               | True               | False                 | False                 | True                 | True                 | nan     |   nan     |      nan     |      nan     | nan     |   nan     |      nan     |      nan     |
| Kidney - Cortex                           | False   |  83 |  0.241 |  0.234 |     0.028 |       -0.828 |        0.599 |  0.304 |    -0.261 |       -2.034 |        0.205 | True               | True               | False                 | False                 | True                 | False                |   0.288 |    -0.198 |       -2.67  |        0.526 |   0.19  |     0.211 |       -1.635 |        1.085 |
| Colon - Sigmoid                           | False   | 364 | -0.071 | -0.081 |    -0.137 |       -1.399 |        4.047 | -0.103 |    -0.444 |       -1.809 |        3.364 | True               | True               | False                 | True                  | True                 | True                 |  -0.18  |    -1.54  |       -7.619 |        1.85  |  -0.149 |    -1.096 |       -5.296 |        1.892 |
| Esophagus - Muscularis                    | False   | 485 | -0.02  |  0.129 |     7.471 |      -36.813 |       68.65  |  0.102 |     6.122 |      -33.911 |       53.375 | True               | True               | False                 | True                  | True                 | True                 | nan     |   nan     |      nan     |      nan     | nan     |   nan     |      nan     |      nan     |
| Colon - Transverse                        | False   | 389 |  0.115 |  0.131 |    -0.143 |       -0.351 |        0.617 |  0.118 |    -0.032 |       -0.358 |        1.453 | True               | True               | True                  | True                  | True                 | True                 |  -0.015 |     1.131 |       -0.187 |        3.069 |   0.014 |     0.88  |       -0.28  |        2.777 |
| Esophagus - Mucosa                        | False   | 539 | -0.082 |  0.052 |     1.637 |        0.119 |       15.5   |  0.021 |     1.262 |       -0.25  |       13.042 | True               | True               | False                 | False                 | True                 | False                | nan     |   nan     |      nan     |      nan     | nan     |   nan     |      nan     |      nan     |
| Liver                                     | False   | 223 |  0.043 |  0.117 |    -1.735 |      -12.129 |        9.982 |  0.037 |     0.143 |       -8.908 |        5.554 | True               | False              | False                 | False                 | False                | False                |   0.101 |    -1.368 |      -17.07  |       13.999 |   0.095 |    -1.219 |      -15.026 |       15.672 |
| Heart - Left Ventricle                    | False   | 402 | -0.131 | -0.009 |     0.932 |        0.173 |        3.454 |  0.03  |     1.227 |        0.147 |        3.811 | True               | True               | True                  | True                  | True                 | True                 |   0.114 |     1.872 |        0.688 |        3.689 |   0.129 |     1.985 |        0.796 |        3.675 |
| Heart - Atrial Appendage                  | False   | 420 | -0.004 |  0.079 |    19.491 |      -18.896 |       26.83  |  0.064 |    16.035 |      -17.615 |       26.873 | True               | True               | False                 | False                 | True                 | True                 |  -0.138 |   -31.116 |      -37.092 |       27.435 |  -0.135 |   -30.45  |      -33.612 |       25.658 |
| Minor Salivary Gland                      | False   | 159 |  0.049 |  0.053 |    -0.096 |       -3.954 |        3.101 |  0.046 |     0.049 |       -4.411 |        3.256 | False              | False              | False                 | False                 | True                 | True                 | nan     |   nan     |      nan     |      nan     | nan     |   nan     |      nan     |      nan     |
| Ovary                                     | False   | 172 | -0.082 | -0.07  |     0.147 |       -1.041 |        2.556 | -0.062 |     0.249 |       -2.756 |        4.431 | True               | True               | False                 | False                 | True                 | False                |  -0.026 |     0.68  |       -1.738 |        4.749 |  -0.004 |     0.95  |       -1.742 |        5.569 |
| Pancreas                                  | False   | 316 |  0.122 |  0.233 |    -0.91  |       -7.862 |        9.721 |  0.239 |    -0.961 |      -10.553 |        9.571 | True               | True               | False                 | False                 | True                 | True                 | nan     |   nan     |      nan     |      nan     | nan     |   nan     |      nan     |      nan     |
| Pituitary                                 | False   | 273 | -0.09  | -0.033 |     0.636 |       -3.734 |        5.481 | -0.037 |     0.593 |       -2.936 |        7.206 | True               | True               | False                 | False                 | True                 | True                 | nan     |   nan     |      nan     |      nan     | nan     |   nan     |      nan     |      nan     |
| Prostate                                  | False   | 234 |  0.122 |  0.179 |    -0.464 |       -2.341 |       -0.115 |  0.182 |    -0.49  |       -2.121 |       -0.056 | True               | True               | False                 | False                 | True                 | True                 |   0.139 |    -0.142 |       -0.928 |        1.152 |   0.09  |     0.261 |       -0.582 |        1.57  |
| Lung                                      | False   | 532 |  0.159 |  0.2   |    -0.259 |       -0.439 |        0.279 |  0.185 |    -0.163 |       -0.4   |        0.708 | True               | True               | True                  | False                 | True                 | True                 |  -0.002 |     1.013 |        0.625 |        1.518 |  -0.031 |     1.196 |        0.768 |        1.77  |
| Nerve - Tibial                            | False   | 584 |  0.056 | -0.021 |     1.371 |       -8.06  |       12.109 | -0.063 |     2.112 |      -11.302 |       18.857 | True               | True               | True                  | True                  | False                | False                | nan     |   nan     |      nan     |      nan     | nan     |   nan     |      nan     |      nan     |
| Muscle - Skeletal                         | False   | 756 |  0.069 |  0.095 |    -0.386 |       -1.012 |       -0.036 |  0.105 |    -0.537 |       -1.356 |        0.605 | True               | True               | False                 | False                 | True                 | True                 | nan     |   nan     |      nan     |      nan     | nan     |   nan     |      nan     |      nan     |
| Small Intestine - Terminal Ileum          | False   | 182 |  0.13  |  0.115 |     0.111 |       -1.019 |        1.172 |  0.113 |     0.13  |       -1.433 |        1.492 | False              | False              | True                  | True                  | True                 | True                 |  -0.048 |     1.373 |       -3.376 |        5.801 |  -0.063 |     1.482 |       -2.785 |        5.177 |
| Skin - Not Sun Exposed (Suprapubic)       | False   | 592 |  0.104 |  0.112 |    -0.082 |       -0.672 |        1.35  |  0.129 |    -0.245 |       -1.216 |        2.642 | True               | True               | True                  | False                 | True                 | True                 |   0.073 |     0.3   |       -1.481 |        5.016 |  -0.013 |     1.127 |       -0.252 |        6.826 |
| Skin - Sun Exposed (Lower leg)            | False   | 667 |  0.102 |  0.1   |     0.02  |       -1.04  |        1.635 |  0.115 |    -0.13  |       -2.175 |        3.321 | True               | True               | False                 | False                 | True                 | True                 |  -0.078 |     1.767 |       -5.665 |       12.776 |  -0.074 |     1.728 |       -4.225 |        9.672 |
| Uterus                                    | False   | 134 | -0.047 |  0.005 |     1.099 |      -10.365 |       11.635 | -0.07  |    -0.482 |       -5.746 |        8.65  | True               | True               | True                  | True                  | False                | False                | nan     |   nan     |      nan     |      nan     | nan     |   nan     |      nan     |      nan     |
| Vagina                                    | False   | 152 |  0.124 |  0.103 |     0.171 |       -0.307 |        2.781 |  0.063 |     0.492 |       -0.28  |        3.526 | True               | True               | False                 | False                 | False                | False                | nan     |   nan     |      nan     |      nan     | nan     |   nan     |      nan     |      nan     |
| Spleen                                    | False   | 237 |  0.252 |  0.258 |    -0.026 |       -0.507 |        0.637 |  0.268 |    -0.067 |       -0.89  |        0.706 | True               | True               | False                 | False                 | True                 | True                 |   0.015 |     0.941 |        0.212 |        1.844 |   0.03  |     0.879 |        0.236 |        1.622 |
| Stomach                                   | False   | 348 |  0.115 |  0.208 |    -0.809 |       -7.204 |        6.634 |  0.182 |    -0.584 |       -6.319 |        5.308 | True               | True               | True                  | True                  | False                | False                | nan     |   nan     |      nan     |      nan     | nan     |   nan     |      nan     |      nan     |
| Testis                                    | False   | 363 | -0.066 |  0.052 |     1.788 |      -11.13  |       14.423 |  0.061 |     1.919 |      -12.709 |       14.658 | True               | False              | False                 | True                  | True                 | True                 | nan     |   nan     |      nan     |      nan     | nan     |   nan     |      nan     |      nan     |
| Thyroid                                   | False   | 618 |  0.012 |  0.044 |    -2.564 |       -8.553 |       10.186 | -0.002 |     1.121 |      -15.743 |       10.411 | True               | True               | False                 | True                  | False                | False                | nan     |   nan     |      nan     |      nan     | nan     |   nan     |      nan     |      nan     |
| Whole Blood                               | False   | 708 |  0.008 | -0.001 |     1.088 |      -19.164 |       14.473 |  0.017 |    -1.104 |      -32.908 |       21.381 | True               | True               | True                  | False                 | True                 | True                 |   0.102 |   -11.365 |      -39.525 |       52.531 |   0.101 |   -11.251 |      -36.587 |       54.064 |

P1: body tissues with W1 rho < 0: 0.35 (Stoeger 2022 expects majority)
P3 degradation detector passed: True
Brain - body median rho: W1 (-0.247, -0.28, -0.124), W4 (-0.163, -0.235, 0.019)

## Decision matrix (protocol section 10)
| tissue                         | platform   |   n_strata |   DECLINE |   REVERSE |   ABSENT | path   |
|:-------------------------------|:-----------|-----------:|----------:|----------:|---------:|:-------|
| blood                          | 10x3       |         17 |         2 |         0 |        0 | C      |
| blood                          | 10x5       |         22 |         0 |         2 |        0 | mixed  |
| breast                         | 10x3       |          3 |         0 |         0 |        0 | null   |
| cortex of kidney               | 10x3       |          3 |         0 |         0 |        0 | null   |
| dorsolateral prefrontal cortex | 10x3       |          3 |         0 |         0 |        0 | null   |
| kidney                         | 10x3       |          4 |         0 |         0 |        0 | null   |
| lung                           | 10x3       |          3 |         0 |         0 |        0 | null   |
| lung parenchyma                | 10x5       |          5 |         0 |         0 |        0 | null   |
| middle temporal gyrus          | 10x3       |          2 |         0 |         0 |        0 | null   |
| peripheral region of retina    | 10x3       |          2 |         0 |         0 |        0 | null   |
| respiratory airway             | 10x3       |          2 |         0 |         0 |        0 | null   |

GTEx Path B criterion (W2-W3 explain >= 50%, CI lower > 0.25, P3 passed): False
Platform effect (Module 1): True
Overall: Path D if groups differ -> paths present: ['C', 'mixed', 'null']
