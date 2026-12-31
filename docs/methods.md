# Statistical methods and information flow

## Site count and session membership

The number of sites $J$ is an input to the core analysis. The sums below run over $j=1,\ldots,J$ with $J\geq 2$. The primary experiments used $J=3$. The first site in the ordered list receives the binary projection sums. A fixed roster means that the same named sites contribute throughout one aggregation session. Each new roster requires a new session.

There are $J(J-1)/2$ site pairs. At fixed scale $F$, the rounding bound per decoded scalar is $J/(2F)$. Both the range check and the required masking work depend on the roster size. The synthetic site-count check measures numerical agreement only. It does not establish a maximum deployment size, communication cost or confidentiality for any given roster.

## Common adjustment

For site $j$, let $X_j$ include the intercept, $G_j$ contain a block of effect allele dosages and $A_j$ be a diagonal matrix of positive weights. The implementation sums local cross-products and solves once per block.

$$
H=\sum_j X_j^T A_j X_j, \qquad L=\sum_j X_j^T A_j G_j, \qquad HC=L.
$$

Each site computes residual genotypes $G_j-X_jC$ with the same coefficients. For a single variant, $Q(A)$ denotes the sum of weighted squared residuals across sites. A separate fit at each site can remove more genotype variation than this shared fit.

## Binary outcomes

[Binary null fitting](../R/binary_null.R) uses a logistic mixed working model with random-effect covariance $\tau I$. Principal components enter as fixed covariates. The algorithm evaluates the score at zero, accepts a nonpositive boundary score and otherwise safeguards average-information steps with a bracket. A positive fitted variance alone does not establish heritability.

For fitted means $\mu$, set $W_{ii}=\mu_i(1-\mu_i)$ and $D_{ii}=W_{ii}/(1+\tau W_{ii})$. The [score test](../R/binary_score.R) estimates $s$ by averaging valid $Q(D)/Q(W)$ ratios over 30 sampled markers with seed 2025. It compares $U^2/V$ to a one-degree-of-freedom chi-square distribution, where $U=g^T(y-\mu)$ and $V=sQ(W)$. Inspect the status column and calibration attributes. For extreme tails, use pchisq with lower.tail=FALSE and log.p=TRUE.

## Quantitative outcomes

With one measurement per individual and identity working covariance, only the sum of the two variance components is identifiable. [Quantitative fitting](../R/continuous.R) uses least squares with a full-model residual variance for each variant. The two-sided t test uses $N-\mathrm{rank}(X)-1$ degrees of freedom. The logP column reports $-\log_{10}(P)$.

## Information flow

The binary null fit sums site contributions in plaintext. During binary association testing the first site receives projection sums and the coordinator receives score and variance sums. The quantitative path delivers aggregated cross-products to the coordinator. [Contribution tests](../tests/test_counts.R) check the number and size of these sums.

[Pairwise masks](../R/aggregation.R) cancel under a fixed roster. The default fixed-point scale is 100,000,000 with arithmetic modulo $2^{48}$. For three sites the maximum absolute rounding error per decoded sum is $1.5 \times 10^{-8}$ before subsequent transformations. This bound does not apply directly to final P values.

All roles execute on one host with access to the data and mask keys. The experiments do not validate isolation between institutions, dropout recovery or protection against disclosure from released statistics. The identity assumption does not demonstrate that participants are unrelated.
