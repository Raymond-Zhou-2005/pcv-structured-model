# A quantitative consequence of Proposition 3

Let X be a non-negative age-by-dose table (or a vector of integrable age densities). Write P(X) for the two sets of marginal totals. Hold all other inputs, including calendar time, intervention rules, feedback maps and the horizon, fixed. Let F(X) be a scalar output of the structured model. A deterministic predictor using only the margins returns g(P(X)).

**Corollary (two-point worst-case error).** For P(A)=P(B)=m,

$$
\max_{X\in\{A,B\}} |F(X)-g(m)|\ \geq\ \tfrac12 |F(A)-F(B)|.
$$

**Proof.** By the triangle inequality,
$$
|F(A)-F(B)|\le |F(A)-g(m)|+|F(B)-g(m)|
\le 2\max_{X\in\{A,B\}}|F(X)-g(m)|.
$$
Equality is attained over unrestricted scalar predictions on this pair at the midpoint of the two outputs. This midpoint requires knowledge of the pair and need not be the output at the midpoint of the states. If F(A)>F(B), any prediction strictly between the outputs underpredicts A and overpredicts B. A prediction outside that interval can have errors of the same sign. The bound alone determines neither sign. QED.

For the linear observable in Proposition 3 with exchanged mass b in each group, the gap is b times the absolute interval cross-difference, so the bound is b times that difference divided by two. For nonlinear feedback or cumulative outcomes use the difference of the two actual outputs. A nonzero linear gap alone need not imply a nonzero difference for every downstream endpoint.

**Extension.** On a margin class with finite supremum U and infimum L of F, the infimum over scalar predictions of the supremum absolute error is (U-L)/2. Apply the two-point inequality to sequences approaching U and L, then use (U+L)/2 for the matching upper bound.

**Application.** For the two constructed populations of 50,000 children, the one-month expected episode totals are 99.5815097264 and 92.2558656915. The bound is 3.6628220174 episodes on at least one population. This is a deterministic absolute-error bound for a two-point problem. It supplies no direction or significance test for costs or vaccination benefits.

## Dynamic closure and feasibility

At month t let X be the table after births and scheduled visits. For a full-margin closure replace X by R(P(X),t) before evaluating feedback and reaction. Apply the original survival, reward, ageing, birth and visit maps to that reconstruction. Thus the input to the next reconstruction is computable from the current margins, t and external inputs. Carry the original sequela stocks and accounting ledgers separately. The structured comparator uses X itself.

The independence rule assigns group mass M_g proportionally to age mass N_a over the full population of mass T, giving M_g N_a/T for T positive (zero otherwise). Summing over either index recovers the other margin.

For the constrained rules let S_g be the allowed ages of group g. Allocate groups from booster down to enrolled zero-dose. At each step assign M_g times the residual age mass on S_g divided by its sum, skipping zero groups. Allocate the residual to the non-programme state. For nested supports, feasibility of X implies that the age mass on S_g covers the combined mass of group g and all previously assigned groups. The latter have used exactly their totals inside S_g. Hence the residual capacity is at least M_g. For disjoint supports earlier groups consume no capacity inside S_g, so the same conclusion follows. Each step remains nonnegative and preserves its group total. The final residual preserves all age totals and sums to the remaining group mass. The scheduled rules and ageing preserve minimum ages and rollout eligibility from one step to the next. With on-time rollout the four enrolled age windows are disjoint. With delayed rollout the supports are nested. These arguments concern cell eligibility. Redistribution may still change future visit counts and the age-specific composition of cohorts.

The late-only rule retains extra information. It applies independence within the post-visit rollout block and preserves all other cells. The same summation argument holds within the block. No future scheduled dose occurs there under the tested rules, so younger ages cannot receive redistributed children through forward ageing. Population feedback can still affect younger survivors and hence future dose counts.
