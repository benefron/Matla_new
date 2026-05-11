# analysis/statistics/ — Statistical Tests

Specialised statistical functions used across the analysis pipeline.

## File reference

| File | Status | Description |
|------|--------|-------------|
| `d_prime.m` | Complete | Signal detection theory d′: computes z-scores from hit and false-alarm rates and returns d′. |
| `MutualInfo.m` | Complete | Mutual information between two continuous variables using kernel density estimation (Moon et al. 1995). Includes `kde` subfunction. |
| `permuted_rm_anova.m` | Partial | Permutation-based repeated-measures ANOVA. Structure is in place but the formula-construction step may need review before use. |
| `updatedPer.m` | Complete | Fast parallel permutation test for differences between group means. Shuffles condition labels across `N` permutations. |

## Usage examples

```matlab
% d-prime
dprime = d_prime(hit_rate, false_alarm_rate);

% Mutual information
mi = MutualInfo(x, y);

% Permutation test
p = updatedPer(group1_data, group2_data, 10000);
```
