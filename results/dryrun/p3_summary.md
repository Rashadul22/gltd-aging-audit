# Phase 3 summary (DRY RUN - permuted ages, not a result)

Specs: 478; errors: 0

## Primary strata classes (N0)
|                                            |   ABSENT |   INCONCLUSIVE |
|:-------------------------------------------|---------:|---------------:|
| ('blood', '10x3')                          |        1 |             16 |
| ('blood', '10x5')                          |        0 |             22 |
| ('breast', '10x3')                         |        0 |              3 |
| ('cortex of kidney', '10x3')               |        0 |              3 |
| ('dorsolateral prefrontal cortex', '10x3') |        0 |              3 |
| ('kidney', '10x3')                         |        0 |              4 |
| ('lung', '10x3')                           |        0 |              3 |
| ('lung parenchyma', '10x5')                |        0 |              5 |
| ('middle temporal gyrus', '10x3')          |        0 |              2 |
| ('peripheral region of retina', '10x3')    |        0 |              2 |
| ('respiratory airway', '10x3')             |        0 |              2 |

Null calibration (one fixed age permutation): DECLINE+REVERSE share = 0.000 (must be <= 0.10)

## Closure (Module 2)
| N0_class     |   sum |   size |
|:-------------|------:|-------:|
| ABSENT       |     0 |      1 |
| INCONCLUSIVE |     0 |     65 |

## Mechanism (Module 3) among DECLINE strata
| mechanism   | count   |
|-------------|---------|

P2 sex check (signed t > 4, amendment A2): 63 / 63

## Tissue median rho (joint donor bootstrap)
| tissue                         | platform   |   n_strata |   median_rho |         lo |        hi |
|:-------------------------------|:-----------|-----------:|-------------:|-----------:|----------:|
| blood                          | 10x3       |         17 |   0.00232102 | -0.0457272 | 0.0427601 |
| blood                          | 10x5       |         22 |   0.0342413  | -0.0810038 | 0.121247  |
| breast                         | 10x3       |          3 |  -0.0445651  | -0.219426  | 0.112952  |
| cortex of kidney               | 10x3       |          3 |  -0.0499004  | -0.203325  | 0.138574  |
| dorsolateral prefrontal cortex | 10x3       |          3 |  -0.02909    | -0.211695  | 0.331906  |
| kidney                         | 10x3       |          4 |   0.172061   | -0.095482  | 0.306651  |
| lung                           | 10x3       |          3 |   0.0258292  | -0.168585  | 0.208584  |
| lung parenchyma                | 10x5       |          5 |   0.162269   | -0.073227  | 0.258796  |
| middle temporal gyrus          | 10x3       |          2 |   0.0207463  | -0.299594  | 0.403701  |
| peripheral region of retina    | 10x3       |          2 |  -0.194077   | -0.400037  | 0.215987  |
| respiratory airway             | 10x3       |          2 |   0.0966018  | -0.269857  | 0.46129   |

## Module 1 platform-and-cohort contrast (blood)
| label           |   rho_10x3 |   rho_10x5 |   delta |     lo |    hi |   S3_delta |   S3_lo |   S3_hi |   S4_delta |   S4_lo |   S4_hi |
|:----------------|-----------:|-----------:|--------:|-------:|------:|-----------:|--------:|--------:|-----------:|--------:|--------:|
| b memory        |     -0.071 |      0.051 |   0.122 | -0.069 | 0.225 |      0.156 |  -0.047 |   0.243 |      0.061 |  -0.078 |   0.159 |
| b naive         |     -0.042 |     -0.016 |   0.025 | -0.136 | 0.161 |      0.041 |  -0.123 |   0.17  |     -0.022 |  -0.141 |   0.1   |
| cd14 mono       |     -0.064 |     -0.039 |   0.025 | -0.114 | 0.15  |      0.05  |  -0.098 |   0.157 |      0.007 |  -0.099 |   0.11  |
| cd16 mono       |     -0.024 |     -0.012 |   0.012 | -0.124 | 0.144 |     -0.01  |  -0.141 |   0.124 |      0.003 |  -0.11  |   0.116 |
| cd4 naive       |     -0.012 |      0.098 |   0.11  | -0.111 | 0.254 |      0.135 |  -0.094 |   0.262 |      0.092 |  -0.079 |   0.202 |
| cd4 tcm         |     -0.016 |      0.109 |   0.125 | -0.104 | 0.255 |      0.178 |  -0.065 |   0.28  |      0.128 |  -0.067 |   0.239 |
| cd4 tem         |      0.051 |      0.037 |  -0.014 | -0.127 | 0.098 |     -0.012 |  -0.128 |   0.098 |     -0.02  |  -0.113 |   0.081 |
| cd4 th1/th17 em |      0.002 |      0.018 |   0.016 | -0.131 | 0.131 |     -0.005 |  -0.145 |   0.114 |      0.009 |  -0.114 |   0.119 |
| cd8 naive       |      0.01  |      0.032 |   0.022 | -0.156 | 0.174 |      0.023 |  -0.144 |   0.172 |      0.026 |  -0.089 |   0.131 |
| cd8 tcm         |      0.022 |      0.036 |   0.014 | -0.133 | 0.151 |      0.052 |  -0.112 |   0.164 |     -0.013 |  -0.119 |   0.121 |
| cd8 tem         |     -0.015 |      0.1   |   0.115 | -0.099 | 0.232 |      0.133 |  -0.083 |   0.245 |      0.072 |  -0.08  |   0.171 |
| mait            |     -0     |      0.103 |   0.103 | -0.051 | 0.2   |      0.136 |  -0.032 |   0.221 |      0.071 |  -0.053 |   0.164 |
| nk              |      0.011 |      0.089 |   0.078 | -0.139 | 0.219 |      0.095 |  -0.123 |   0.224 |      0.049 |  -0.106 |   0.169 |
| t cd4           |      0.009 |      0.002 |  -0.007 | -0.146 | 0.131 |      0.002 |  -0.141 |   0.138 |     -0.044 |  -0.153 |   0.092 |
| t cd8           |      0.025 |     -0.071 |  -0.096 | -0.181 | 0.062 |     -0.061 |  -0.161 |   0.083 |     -0.087 |  -0.165 |   0.055 |
| tgd             |      0.032 |      0.001 |  -0.03  | -0.14  | 0.124 |     -0.021 |  -0.148 |   0.128 |     -0.051 |  -0.129 |   0.091 |
| treg            |      0.041 |      0.061 |   0.02  | -0.132 | 0.134 |      0.033 |  -0.125 |   0.144 |     -0.005 |  -0.123 |   0.108 |

Platform effect called: False

## Neuron vs glial
| tissue                         |   neuron |   glial |   diff_lo |   diff_hi |
|:-------------------------------|---------:|--------:|----------:|----------:|
| dorsolateral prefrontal cortex |   -0.029 |   0.192 |    -0.47  |     0.16  |
| middle temporal gyrus          |   -0.029 |   0.071 |    -0.265 |     0.206 |
| peripheral region of retina    |   -0.269 |  -0.12  |    -0.379 |     0.313 |

## GTEx waterfall
| tissue                                    | brain   |   n |     W1 |     W2 |   frac_W2 |   frac_W2_lo |   frac_W2_hi |     W3 |   frac_W3 |   frac_W3_lo |   frac_W3_hi | P3_SMRIN_L_excl0   | P3_SMRIN_U_excl0   | P3_SMTSISCH_L_excl0   | P3_SMTSISCH_U_excl0   | P3_SM3PBMN_L_excl0   | P3_SM3PBMN_U_excl0   |      W4 |   frac_W4 |   frac_W4_lo |   frac_W4_hi |      W5 |   frac_W5 |   frac_W5_lo |   frac_W5_hi |
|:------------------------------------------|:--------|----:|-------:|-------:|----------:|-------------:|-------------:|-------:|----------:|-------------:|-------------:|:-------------------|:-------------------|:----------------------|:----------------------|:---------------------|:---------------------|--------:|----------:|-------------:|-------------:|--------:|----------:|-------------:|-------------:|
| Artery - Coronary                         | False   | 231 | -0.108 | -0.121 |    -0.117 |       -3.073 |        2.185 | -0.081 |     0.25  |       -3.588 |        3.48  | True               | True               | False                 | False                 | True                 | True                 | nan     |   nan     |      nan     |      nan     | nan     |   nan     |      nan     |      nan     |
| Brain - Amygdala                          | True    | 131 | -0.049 |  0     |     1.002 |       -6.181 |        5.492 | -0.047 |     0.045 |       -4.974 |        6.641 | True               | True               | False                 | False                 | True                 | True                 |  -0.02  |     0.6   |       -5.686 |        8.121 |   0.011 |     1.221 |       -7.433 |       10.12  |
| Adrenal Gland                             | False   | 252 | -0.219 | -0.215 |     0.017 |       -2.487 |        2.338 | -0.212 |     0.028 |       -3.616 |        2.543 | True               | True               | False                 | False                 | True                 | True                 | nan     |   nan     |      nan     |      nan     | nan     |   nan     |      nan     |      nan     |
| Brain - Anterior cingulate cortex (BA24)  | True    | 170 | -0.045 | -0.068 |    -0.52  |       -5.352 |        5.73  | -0.002 |     0.948 |       -6.392 |        8.596 | True               | True               | False                 | False                 | True                 | True                 |   0.039 |     1.871 |       -8.641 |       11.774 |  -0.005 |     0.888 |       -9.45  |       12.021 |
| Adipose - Visceral (Omentum)              | False   | 524 |  0.131 |  0.036 |     0.728 |       -4.197 |        6.149 |  0.034 |     0.742 |       -3.822 |        8.154 | True               | False              | False                 | False                 | True                 | True                 |   0.086 |     0.341 |       -4.065 |        4.886 |   0.071 |     0.458 |       -4.882 |        6.582 |
| Brain - Caudate (basal ganglia)           | True    | 238 | -0.146 | -0.134 |     0.085 |       -3.608 |        3.779 | -0.147 |    -0.006 |       -4.375 |        4.164 | True               | True               | False                 | False                 | True                 | True                 |  -0.164 |    -0.122 |       -5.642 |        5.094 |  -0.219 |    -0.497 |       -5.969 |        7.173 |
| Brain - Cerebellar Hemisphere             | True    | 214 | -0.118 | -0.171 |    -0.447 |       -7.417 |        5.465 | -0.149 |    -0.262 |       -9.068 |        5.292 | True               | True               | False                 | False                 | True                 | True                 |  -0.142 |    -0.196 |       -9.555 |        6.039 |  -0.024 |     0.799 |       -7.062 |       10.339 |
| Artery - Aorta                            | False   | 413 | -0.202 | -0.234 |    -0.157 |       -2.094 |        1.828 | -0.201 |     0.005 |       -2.034 |        1.962 | True               | True               | False                 | True                  | True                 | True                 | nan     |   nan     |      nan     |      nan     | nan     |   nan     |      nan     |      nan     |
| Adipose - Subcutaneous                    | False   | 632 |  0.137 |  0.109 |     0.205 |       -3.465 |        5.616 |  0.113 |     0.175 |       -4.097 |        6.119 | False              | False              | True                  | False                 | True                 | True                 |   0.106 |     0.228 |       -3.814 |        6.763 |   0.105 |     0.236 |       -3.83  |        4.832 |
| Artery - Tibial                           | False   | 618 |  0.05  |  0.002 |     0.968 |       -5.531 |        3.555 |  0.072 |    -0.446 |       -3.827 |        5.471 | True               | True               | True                  | False                 | False                | False                | nan     |   nan     |      nan     |      nan     | nan     |   nan     |      nan     |      nan     |
| Brain - Hippocampus                       | True    | 181 |  0.093 |  0.098 |    -0.061 |       -1.753 |        2.778 |  0.077 |     0.166 |       -3.111 |        3.804 | True               | True               | False                 | False                 | True                 | True                 |   0.109 |    -0.175 |       -6.586 |        4.905 |   0.075 |     0.196 |       -6.077 |        5.149 |
| Brain - Cerebellum                        | True    | 238 |  0.118 |  0.112 |     0.058 |       -3.641 |        3.029 |  0.135 |    -0.138 |       -4.237 |        4.202 | True               | True               | False                 | False                 | False                | False                |   0.104 |     0.124 |       -5.706 |        5.729 |   0.134 |    -0.129 |       -6.082 |        6.99  |
| Brain - Frontal Cortex (BA9)              | True    | 195 |  0.049 | -0.058 |     2.179 |       -7.081 |        9.886 | -0.085 |     2.747 |       -9.338 |       15.48  | True               | True               | False                 | False                 | True                 | True                 |  -0.127 |     3.588 |      -12.776 |       15.779 |  -0.168 |     4.444 |      -14.053 |       18.083 |
| Brain - Cortex                            | True    | 244 | -0.081 | -0.016 |     0.798 |       -5.985 |        5.161 | -0.044 |     0.457 |       -6.73  |        4.988 | True               | True               | False                 | False                 | False                | False                |  -0.067 |     0.169 |       -8.12  |        5.75  |  -0.055 |     0.312 |       -7.897 |        5.832 |
| Brain - Hypothalamus                      | True    | 184 |  0.036 |  0.008 |     0.788 |       -6.076 |        9.085 | -0.034 |     1.95  |      -11.514 |       18.32  | True               | True               | False                 | False                 | True                 | True                 |  -0.053 |     2.465 |      -14.352 |       23.89  |  -0.05  |     2.397 |      -15.361 |       26.023 |
| Brain - Putamen (basal ganglia)           | True    | 196 |  0.139 |  0.094 |     0.322 |       -2.855 |        3.436 |  0.071 |     0.491 |       -4.148 |        5.901 | True               | True               | False                 | False                 | True                 | True                 |   0.054 |     0.612 |       -4.825 |        6.391 |   0.079 |     0.431 |       -3.516 |        5.824 |
| Brain - Spinal cord (cervical c-1)        | True    | 151 | -0.057 |  0.075 |     2.312 |      -11.915 |       13.024 |  0.008 |     1.136 |       -5.119 |        7.135 | True               | True               | False                 | False                 | True                 | True                 |  -0.018 |     0.682 |       -9.177 |       10.573 |  -0.087 |    -0.517 |       -9.662 |       15.685 |
| Brain - Substantia nigra                  | True    | 135 |  0.026 | -0.001 |     1.03  |       -7.281 |        4.579 | -0.037 |     2.426 |      -19.783 |       10.069 | True               | False              | False                 | False                 | True                 | True                 |  -0.074 |     3.869 |      -24.295 |       18.931 |  -0.072 |     3.808 |      -23.126 |       16.751 |
| Brain - Nucleus accumbens (basal ganglia) | True    | 225 |  0.323 |  0.327 |    -0.014 |       -2.179 |        0.789 |  0.288 |     0.107 |       -1.737 |        1.201 | True               | True               | False                 | False                 | True                 | True                 |   0.208 |     0.355 |       -1.277 |        1.708 |   0.107 |     0.67  |       -0.698 |        2.066 |
| Breast - Mammary Tissue                   | False   | 444 |  0.15  |  0.097 |     0.355 |       -3.074 |        3.904 |  0.109 |     0.276 |       -4.098 |        3.957 | False              | False              | False                 | False                 | False                | False                |   0.011 |     0.928 |       -3.539 |        7.458 |   0.04  |     0.734 |       -3.637 |        7.86  |
| Kidney - Cortex                           | False   |  83 | -0.111 | -0.049 |     0.562 |       -4.206 |        5.328 | -0.015 |     0.866 |       -6.835 |        6.534 | True               | True               | False                 | False                 | True                 | False                |  -0.059 |     0.472 |       -7.265 |       10.87  |  -0.067 |     0.4   |       -6.921 |       11.371 |
| Esophagus - Gastroesophageal Junction     | False   | 359 | -0.224 | -0.19  |     0.153 |       -0.396 |        0.854 | -0.222 |     0.01  |       -1.353 |        0.694 | True               | True               | False                 | False                 | True                 | True                 | nan     |   nan     |      nan     |      nan     | nan     |   nan     |      nan     |      nan     |
| Liver                                     | False   | 223 |  0.09  |  0.113 |    -0.261 |       -3.022 |        2.315 |  0.136 |    -0.514 |       -5.967 |        5.571 | True               | False              | False                 | False                 | False                | False                |   0.086 |     0.04  |       -7.621 |        9.216 |   0.075 |     0.166 |       -6.722 |        9.15  |
| Colon - Sigmoid                           | False   | 364 | -0.011 | -0.008 |     0.294 |       -2.843 |        3.035 | -0.01  |     0.105 |       -4.43  |        4.539 | True               | True               | False                 | True                  | True                 | True                 |   0.014 |     2.29  |       -7.491 |        9.65  |   0.053 |     5.859 |      -10.055 |       12.451 |
| Esophagus - Muscularis                    | False   | 485 | -0.001 |  0.041 |    41.465 |       -5.128 |        4.706 |  0.066 |    65.815 |       -7.299 |        6.645 | True               | True               | False                 | True                  | True                 | True                 | nan     |   nan     |      nan     |      nan     | nan     |   nan     |      nan     |      nan     |
| Colon - Transverse                        | False   | 389 |  0.049 | -0.128 |     3.61  |      -10.821 |       19.088 | -0.162 |     4.289 |      -13.973 |       22.86  | True               | True               | True                  | True                  | True                 | True                 |  -0.101 |     3.06  |      -12.472 |       15.303 |  -0.037 |     1.755 |       -8.461 |       12.729 |
| Heart - Left Ventricle                    | False   | 402 | -0.175 | -0.122 |     0.306 |       -2.166 |        4.269 | -0.032 |     0.819 |       -3.693 |        7.107 | True               | True               | True                  | True                  | True                 | True                 |  -0.012 |     0.932 |       -1.945 |        4.749 |   0.006 |     1.034 |       -1.635 |        4.395 |
| Heart - Atrial Appendage                  | False   | 420 |  0.098 |  0.164 |    -0.684 |       -7.935 |        6.754 |  0.165 |    -0.689 |       -8.353 |        7.13  | True               | True               | False                 | False                 | True                 | True                 |   0.147 |    -0.501 |      -13.022 |        9.484 |   0.159 |    -0.627 |      -13.591 |       10.596 |
| Esophagus - Mucosa                        | False   | 539 | -0.117 | -0.091 |     0.221 |       -3.326 |        3.687 | -0.094 |     0.195 |       -3.139 |        4.191 | True               | True               | False                 | False                 | True                 | False                | nan     |   nan     |      nan     |      nan     | nan     |   nan     |      nan     |      nan     |
| Minor Salivary Gland                      | False   | 159 | -0.037 | -0.026 |     0.303 |       -1.903 |        1.934 | -0.078 |    -1.083 |       -6.185 |        6.102 | False              | False              | False                 | False                 | True                 | True                 | nan     |   nan     |      nan     |      nan     | nan     |   nan     |      nan     |      nan     |
| Lung                                      | False   | 532 |  0.099 |  0.049 |     0.508 |       -4.206 |        4.172 |  0.053 |     0.46  |       -3.941 |        4.334 | True               | True               | True                  | False                 | True                 | True                 |  -0.005 |     1.054 |       -1.739 |        4.327 |   0.01  |     0.897 |       -2.001 |        4.143 |
| Ovary                                     | False   | 172 | -0.076 | -0.019 |     0.748 |       -8.047 |        8.211 | -0.026 |     0.663 |       -7.447 |        5.584 | True               | True               | False                 | False                 | True                 | False                |   0.036 |     1.465 |      -13.007 |       10.967 |  -0.058 |     0.235 |       -7.135 |        9.885 |
| Pancreas                                  | False   | 316 |  0.013 |  0.06  |    -3.43  |       -5.288 |        5.913 |  0.078 |    -4.792 |       -7.429 |        9.857 | True               | True               | False                 | False                 | True                 | True                 | nan     |   nan     |      nan     |      nan     | nan     |   nan     |      nan     |      nan     |
| Pituitary                                 | False   | 273 |  0.127 |  0.134 |    -0.051 |       -2.139 |        0.804 |  0.088 |     0.307 |       -1.782 |        3.291 | True               | True               | False                 | False                 | True                 | True                 | nan     |   nan     |      nan     |      nan     | nan     |   nan     |      nan     |      nan     |
| Prostate                                  | False   | 234 |  0.124 |  0.176 |    -0.419 |       -6.969 |        7.446 |  0.178 |    -0.436 |       -7.799 |        9.906 | True               | True               | False                 | False                 | True                 | True                 |   0.147 |    -0.188 |      -10.851 |        8.853 |   0.193 |    -0.562 |      -19.069 |       15.774 |
| Nerve - Tibial                            | False   | 584 |  0.093 |  0.039 |     0.586 |       -4.763 |        4.313 |  0.002 |     0.981 |       -6.639 |        5.789 | True               | True               | True                  | True                  | False                | False                | nan     |   nan     |      nan     |      nan     | nan     |   nan     |      nan     |      nan     |
| Muscle - Skeletal                         | False   | 756 |  0.098 |  0.126 |    -0.296 |       -2.669 |        2.323 |  0.135 |    -0.383 |       -4.671 |        4.268 | True               | True               | False                 | False                 | True                 | True                 | nan     |   nan     |      nan     |      nan     | nan     |   nan     |      nan     |      nan     |
| Small Intestine - Terminal Ileum          | False   | 182 | -0.179 | -0.233 |    -0.3   |       -3.92  |        1.244 | -0.166 |     0.073 |       -2.825 |        1.329 | False              | False              | True                  | True                  | True                 | True                 |  -0.055 |     0.695 |       -3.247 |        3.036 |   0.008 |     1.047 |       -2.392 |        4.089 |
| Skin - Not Sun Exposed (Suprapubic)       | False   | 592 | -0.147 | -0.158 |    -0.077 |       -3.184 |        1.619 | -0.16  |    -0.087 |       -4.782 |        2.015 | True               | True               | True                  | False                 | True                 | True                 |  -0.265 |    -0.8   |      -12.293 |        7.33  |  -0.182 |    -0.236 |       -7.965 |        5.665 |
| Skin - Sun Exposed (Lower leg)            | False   | 667 |  0.151 |  0.162 |    -0.071 |       -1.095 |        0.879 |  0.151 |     0.002 |       -1.406 |        1.828 | True               | True               | False                 | False                 | True                 | True                 |   0.108 |     0.288 |       -3.565 |        4.504 |   0.034 |     0.778 |       -4.445 |        4.606 |
| Spleen                                    | False   | 237 | -0.201 | -0.167 |     0.168 |       -2.647 |        3.084 | -0.114 |     0.432 |       -4.589 |        6.177 | True               | True               | False                 | False                 | True                 | True                 |  -0.271 |    -0.348 |      -11.375 |       11.526 |  -0.217 |    -0.079 |       -9.601 |        9.298 |
| Uterus                                    | False   | 134 | -0.088 | -0.023 |     0.738 |      -10.037 |        9.28  | -0.005 |     0.94  |      -11.838 |       10.741 | True               | True               | True                  | True                  | False                | False                | nan     |   nan     |      nan     |      nan     | nan     |   nan     |      nan     |      nan     |
| Stomach                                   | False   | 348 | -0.112 | -0.169 |    -0.51  |       -6.407 |        4.819 | -0.18  |    -0.608 |       -8.147 |        6.078 | True               | True               | True                  | True                  | False                | False                | nan     |   nan     |      nan     |      nan     | nan     |   nan     |      nan     |      nan     |
| Vagina                                    | False   | 152 |  0.019 |  0.023 |    -0.199 |       -4.015 |        6.108 | -0.003 |     1.169 |       -5.925 |        7.343 | True               | True               | False                 | False                 | False                | False                | nan     |   nan     |      nan     |      nan     | nan     |   nan     |      nan     |      nan     |
| Testis                                    | False   | 363 |  0.076 |  0.088 |    -0.159 |       -3.39  |        4.447 |  0.099 |    -0.295 |       -3.834 |        4.564 | True               | False              | False                 | True                  | True                 | True                 | nan     |   nan     |      nan     |      nan     | nan     |   nan     |      nan     |      nan     |
| Thyroid                                   | False   | 618 |  0.142 |  0.119 |     0.159 |       -1.131 |        1.916 |  0.113 |     0.205 |       -1.972 |        1.964 | True               | True               | False                 | True                  | False                | False                | nan     |   nan     |      nan     |      nan     | nan     |   nan     |      nan     |      nan     |
| Whole Blood                               | False   | 708 | -0.003 |  0.035 |    10.888 |       -7.819 |        7.928 |  0.099 |    29.268 |       -9.129 |       13.171 | True               | True               | True                  | False                 | True                 | True                 |   0.033 |    10.552 |       -4.334 |        7.794 |   0.051 |    15.6   |       -4.814 |        8.828 |

P1: body tissues with W1 rho < 0: 0.50 (Stoeger 2022 expects majority)
P3 degradation detector passed: True
Brain - body median rho: W1 (0.019, -0.099, 0.144), W4 (-0.034, -0.143, 0.088)

## Decision matrix (protocol section 10)
| tissue                         | platform   |   n_strata |   DECLINE |   REVERSE |   ABSENT | path   |
|:-------------------------------|:-----------|-----------:|----------:|----------:|---------:|:-------|
| blood                          | 10x3       |         17 |         0 |         0 |        1 | null   |
| blood                          | 10x5       |         22 |         0 |         0 |        0 | null   |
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
Platform effect (Module 1): False
Overall: Path D if groups differ -> paths present: ['null']
