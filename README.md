# How Much Is Adaptive Measurement Order Worth?

**Matin Azadmanesh**  ·  Research preprint  ·  December 2026

[Read the paper](paper.pdf) · [LaTeX source](paper.tex) · [Experiment and certificate code](experiments.py) · [Run the experiments](#reproduce-the-results)

Suppose you have a thousand sensors. You need to know whether their average offset is positive or negative. You can read a noisy shared channel in one step, or you can read every sensor individually for a much clearer answer. Each reading costs the same. **How long should you keep trying the shared channel before committing to a full survey?**

Both investigators in this paper can stop as soon as the evidence is convincing. One must plan the measurement order in advance. The other can change the plan after seeing the data. The difference between their best achievable costs measures the value of that one extra freedom.

> [!IMPORTANT]
> At directional error $10^{-6}$, adapting the measurement order saves **more than 8.06% and less than 21.69%** in optimal worst-case normalized expected cost in the model below. The bounds cover a continuous range of effects and every dimension divisible by 1,000. The exact saving is open.

[The problem](#the-problem) · [What is proved](#what-is-proved) · [The decision rule](#the-decision-rule) · [Inside the proof](#inside-the-proof) · [Simulated costs](#simulated-costs) · [Scope](#scope-and-open-questions)

## The problem

Let the unknown offsets be $\beta_1,\ldots,\beta_s$. The only quantity we need to classify is their average

$$
\theta = \frac{1}{s}\sum_{i=1}^s \beta_i.
$$

Each action returns one observation with fresh independent Gaussian noise of variance one.

| Action | Distribution | What it tells us |
| --- | --- | --- |
| Read the shared channel | $N(\theta/10,1)$ | Immediate evidence about the average, attenuated by a factor of ten |
| Read sensor $i$ | $N(\beta_i,1)$ | A direct measurement of one component |
| Complete a fresh survey | Average distributed as $N(\theta,1/s)$ | A precise aggregate after $s$ actions, one per sensor |

Why could the last sensor matter so much? Imagine that the first 999 offsets sum to 20, and you somehow know them exactly. A last offset of $-19$ makes the total positive. A last offset of $-21$ makes it negative. The first 999 measurements alone cannot distinguish these cases. The shared channel can start distinguishing them immediately.

There is no assumed bound or probability distribution on the offsets. The procedure has to work for every vector with a nonzero mean. If it stops at action $\tau$ and reports a sign $D$, we require almost sure stopping and

$$
\Pr_{\beta}\bigl(D\ne\operatorname{sign}(\theta)\bigr)\le\alpha.
$$

### What can each policy do?

| Decision | Fixed order | Adaptive order |
| --- | :---: | :---: |
| Use a random seed before the first observation | Yes | Yes |
| Repeat sensors or interleave instruments | Yes | Yes |
| Stop early and choose a sign using all observations | Yes | Yes |
| Change the next measurement in response to an observation | No | Yes |

A fixed policy may draw an entire random sequence in advance and use only its initial segment. Comparing with a procedure forced to run to a fixed sample size would give adaptive ordering credit for the benefits of early stopping.

### How cost is measured

One survey unit is $s$ readings. Write $b=\sqrt{2\log(1/\alpha)}$ and index the magnitude of the effect by $u$.

$$
|\theta|=x(u)=\frac{10b}{\sqrt{su}},\qquad
u\in U=[1/2,25],\qquad w(u)=\min(u,1).
$$

**Smaller $u$ means a stronger signal.** After $su$ shared readings, when this is an integer, the standardized sum has mean of magnitude $b$. A survey costs one unit. The benchmark $w(u)$ uses the shorter of these two nominal times. It is a normalization for the finite problem, with an asymptotic justification in Section 6.

For example, if $s=1000$, a mean cost of 630 readings at $u=0.5$ scores $630/500=1.26$. At $u=2$, a mean cost of 1,260 readings scores the same. These examples illustrate the units.

For each policy class $\mathcal C$, the paper studies

$$
V_{\mathcal C}(U)=
\inf_{\pi\in\mathcal C}
\sup_{u\in U}
\sup_{\beta:\,|\theta|=x(u)}
\frac{\mathbb E_\beta^\pi[\tau]}{s\,w(u)}.
$$

Read this from the inside out. Evaluate one policy at its hardest configuration of offsets and its hardest effect. Then take the infimum over valid policies. The policy never receives $u$ as input. Only the cost evaluation is restricted to $U$. The error requirement applies at every nonzero mean.

## What is proved

**Theorem 7** gives the following bounds for every positive multiple of 1,000 sensors. Each row uses a separate set of rule constants. The last column bounds $1-V_{\mathrm{ad}}/V_{\mathrm{fix}}$.

| Directional error | Optimal fixed cost | Optimal adaptive cost | Strict bounds on saving |
| ---: | ---: | ---: | ---: |
| $10^{-3}$ | [1.343205, 1.469920] | [1.158851, 1.322912] | 1.51% to 21.17% |
| **$10^{-6}$** | **[1.387297, 1.463997]** | **[1.146521, 1.275440]** | **8.06% to 21.69%** |
| $10^{-12}$ | [1.397075, 1.444554] | [1.118182, 1.232556] | 11.77% to 22.60% |

The middle row illustrates the logic. Every fixed policy costs at least 1.387297 in the stated worst-case metric. One explicit adaptive policy costs at most 1.275440. That proves a separation even if someone later discovers a better fixed schedule.

$$
1-\frac{1.275440}{1.387297}
\ \le\ 1-\frac{V_{\mathrm{ad}}}{V_{\mathrm{fix}}}
\ \le\ 1-\frac{1.146521}{1.463997}.
$$

The two outer numbers come from different pairs of bounds. Their width measures what is still unknown about the optima. The worst effects for the two classes can differ.

For other integers $s\ge3$, add $2/s$ to each **upper** cost endpoint before computing the percentages. This suffices to prove a positive saving for all $s\ge99$, $18$ and $13$ in the three rows, respectively. At fixed $\alpha$ and $u$, the effect magnitude changes with dimension as $1/\sqrt{s}$.

## The decision rule

Here is the adaptive rule for $s=1000$ and $\alpha=10^{-6}$. Let $Y_n$ be the sum of the first $n$ shared readings divided by $\sqrt n$. The first two checks decide which instrument to use. A separate, higher threshold controls when the rule can report a sign.

1. **After 120 readings**, switch to surveys if $|Y_{120}|<1.450$. Otherwise remember the direction $e=\operatorname{sign}(Y_{120})$.
2. **After 337 readings**, switch to surveys if $eY_{337}<2.911$. A large reversal of direction triggers a survey too.
3. **If both checks pass**, begin testing immediately at 337. At the first crossing of an absolute threshold below, report the current sign. Use the cumulative sum, including the pilot data. If no crossing occurs, switch to surveys after 940 readings.

| Shared readings | 337 | 415 | 487 | 571 | 672 | 791 | 940 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Report if absolute statistic reaches | 5.161 | 5.251 | 5.169 | 5.150 | 5.172 | 5.220 | 4.991 |

**Once surveys start**, take fresh readings of all sensors. After survey $\ell$, use all completed survey readings $W_{ri}$ to compute

$$
Z_\ell=\frac{\sum_{r=1}^{\ell}\sum_{i=1}^{s} W_{ri}}{\sqrt{\ell s}}.
$$

Report its sign if $|Z_\ell|\ge\sqrt{5.5^2+4\log\ell}$. Otherwise take another survey. There is no forced report at a preset limit.

**A sample path.** Suppose $Y_{120}=1.9$ and $Y_{337}=3.4$. The rule keeps taking shared readings. If $Y_{415}=5.3$, it reports positive after 415 actions. Had $Y_{337}$ been $-3.4$, it would instead have started a survey, with the first survey decision at 1,337 actions.

The fixed policy used for the upper bound flips a coin before any readings. With probability 0.694 it schedules six shared-channel tests through reading 667 followed by surveys. Otherwise it starts surveys immediately. Section 5 gives the complete schedules at all three error levels.

## Inside the proof

### Why a randomized order still has to wait

The proof averages over increasingly variable sensor offsets with their mean held fixed. Any worst-case guarantee must survive this averaging. Even an observer given the **exact means** of the first $s-1$ distinct sensors learns arbitrarily little about the sign from those means as the spread grows. Exchangeability makes this argument work when the order of visits depends on earlier readings.

For a fixed schedule, the number of shared readings planned before the last new sensor is known once the random seed is fixed. This creates a cost that can be integrated over time. A subtlety matters here. One seed may spend more than $\alpha$ on false positives. Lemma 4 keeps the actual conditional probability for each seed. Lemma 8 charges for it and uses the constraint only after averaging across seeds.

### Why two checks are computationally tractable

Write $Y_1$ and $Y_2$ for the standardized statistics at the two screening times $t_1<t_2$, and set $\rho=\sqrt{t_1/t_2}$. Gaussian conditioning gives

$$
Y_1\mid Y_2=y\ \sim\ N(\rho y,1-\rho^2).
$$

The unknown drift cancels. Given the second statistic, the probability of passing the first screen in a particular direction is a single normal tail. This reduces the two-screen cost bound to a one-dimensional integral. The code encloses that integral over whole ranges of the drift, rounding each contribution in the direction needed for an upper bound.

The error calculation uses a different argument. Imagine generating all the Gaussian streams in advance. A wrong report requires at least one wrong-direction threshold crossing in these streams. Summing their tail probabilities controls the error even though the rule chooses which tests to reach.

### How much improvement could still be hiding?

To bound the adaptive optimum from below, give the investigator an advantage. At any time it may buy a perfectly correct answer for one survey unit. It may also continue collecting shared readings or report early at a price charged under zero drift. A backward recursion chooses the least expensive option at each state. After accounting for that price and the time discretization, a lower bound for this easier problem gives a lower bound for the original one. Appendix C describes the arithmetic.

Two narrower comparisons in Appendix B help interpret the remaining uncertainty at $10^{-6}$.

- Optimizing the weights and price in Lemma 8 can raise the certified fixed lower bound by at most **0.001442**. This ceiling applies to that particular proof.
- The two-screen policy improves worst normalized cost by **more than 0.50%** over one specified earlier policy. Its reporting schedule also changed, so this comparison leaves open what the best single-screen policy could do.

### What carries over to other problems?

For any finite Gaussian linear measurement menu with a single estimable contrast, let $\sigma$ be the smallest number of measurements with positive weight in a $c$-optimal design. Theorem 1 constructs a deterministic order that matches an adaptive policy's worst-case guarantees at each effect size with at most $\sigma-1$ extra readings. Proposition 13 gives a two-effect example where the required excess is $\sigma/4+o(\sigma)$.

In the sensor model with $\alpha=1/s$ and growing $s$, planning a switch becomes a **rent-or-buy problem**. Pay for shared readings until time $T$. If the signal resolves by then, pay $u$. Otherwise pay $T+1$ for the readings and the survey. On $[a,25]$ with fixed $0<a<1$, the optimal adaptive cost tends to one and the fixed cost tends to

$$
C_a=\frac{1}{1-(1-a)e^{a-1}}.
$$

At $a=1/2$ this is about 1.4353. The familiar $e/(e-1)$ arises when the lower endpoint shrinks as specified in Section 6. Neither limit supplies the finite percentages above.

## Reproduce the results

Use **Python 3.9 or later** with the standard library. No package installation, data download or GPU is required. Run these commands from the repository root with assertions enabled. On Windows, `py` can replace `python3`.

```bash
python3 experiments.py check
python3 experiments.py certify
python3 experiments.py simulate --power 6 --trials 10000 --csv results.csv
```

| Command | What it does | What to expect |
| --- | --- | --- |
| `check` | Exercises the measurement rules and checks the separate deadline calculation in Section 7 | 123 policy traces and a final `PASS` |
| `certify` | Verifies the numerical inequalities used for both endpoints of both policy classes | Three rows of bounds, reported in millionths, and a `PASS` for each |
| `simulate` | Samples independent Gaussian sums at the selected effects | A row for each policy and effect in the CSV |

The full certificate took about a minute on one CPU with Python 3.12.16. A printed cost of `1275440` means 1.275440. The calculations check the published constants. They do not repeat the exploratory search that selected them.

<details>
<summary><strong>Other dimensions, a custom effect grid and resuming a run</strong></summary>

```bash
python3 experiments.py certify --power 6 --dimension 1000000
python3 experiments.py certify --power 3 --dimension 99
python3 experiments.py simulate --power 6 --dimension 1000 --u 0.5 1 2 25 --seed 42 --trials 50000 --csv custom.csv
python3 experiments.py --help
```

- `--power` sets the error to ten raised to the negative of the given integer. Choose 3, 6 or 12. Omit it to run all three.
- `--dimension` defaults to 1,000. Between physical readings, the rule uses a conditional Gaussian bridge and charges for the whole last reading. The 99-sensor example exercises this correction in the cost bounds.
- `--u` selects simulation points in the closed interval from 0.5 to 25. It cannot change the certificate interval.
- Rerun the same simulation command to resume. The script flushes each completed row and skips matching entries using power, dimension, policy, effect, trial count and seed. An unfinished configuration restarts. Use a fresh CSV after modifying the code. Keep separate files for simultaneous jobs.

</details>

## Simulated costs

These are selected rows from the simulation command above with seed 20261219. The full run uses ten effects, two policies and 10,000 independent paths per combination. Values are normalized means ± one Monte Carlo standard error. Figure 2 in the paper plots all ten effects with bars of 1.96 standard errors.

| Effect index $u$ | Fixed mixture | Adaptive rule | Adaptive paths reaching a survey |
| ---: | ---: | ---: | ---: |
| 0.5 | 1.4547 ± 0.0071 | 1.2640 ± 0.0060 | 17.37% |
| 1 | 1.2306 ± 0.0044 | 1.1141 ± 0.0039 | 65.69% |
| 2 | 1.4302 ± 0.0034 | 1.2666 ± 0.0029 | 95.31% |
| 5 | 1.4605 ± 0.0031 | 1.2017 ± 0.0018 | 99.74% |
| 25 | 1.4609 ± 0.0031 | 1.1614 ± 0.0011 | 100.00% |

At the strongest effect, the adaptive rule usually finishes on shared readings alone. At the weakest effect, almost every path needs a survey under either policy. There the adaptive rule saves time by starting it sooner.

The simulator samples sums directly because the rules use only shared-channel sums and complete survey totals. It uses positive effects by sign symmetry. The CSV also records average survey count and observed wrong signs.

> [!NOTE]
> The simulations describe two particular policies. A finite grid cannot certify the maximum over a continuum, and 10,000 paths cannot establish a one-in-a-million error guarantee. The drift cell with the largest certified upper bound need not contain the worst effect.

## Scope and open questions

The model assumes independent Gaussian noise, known variance, equal costs and unrestricted offsets. A credible bound on sensor variation could make partial surveys much more useful. Correlation, unequal costs or several target contrasts would require new analysis. These results make no performance claim about trained reinforcement learning agents or physical sensors.

The main open questions are the exact finite optimal values, how many chances to switch are useful, and the best universal leading constant in the additive delay bound. The numerical checks can be rerun independently. The mathematical reductions still require independent review.

## Repository guide

| File | Contents |
| --- | --- |
| [paper.pdf](paper.pdf) | Manuscript, proofs, references, cost plots and arithmetic appendix |
| [paper.tex](paper.tex) | Self-contained LaTeX with embedded bibliography, figures and verification code |
| [experiments.py](experiments.py) | Policies, numerical certificates, deterministic tests, simulation and CSV logging |
| [README.md](README.md) | This guide |
| [LICENSE](LICENSE) | MIT License for the code |

To rebuild the PDF, use a standard TeX Live installation with pdfLaTeX. The figures and bibliography are embedded. No external assets, BibTeX run or shell escape are needed.

```bash
pdflatex -interaction=nonstopmode -halt-on-error paper.tex
pdflatex -interaction=nonstopmode -halt-on-error paper.tex
pdflatex -interaction=nonstopmode -halt-on-error paper.tex
```

### Suggested citation

Matin Azadmanesh (2026). *How Much Is Adaptive Measurement Order Worth? A General Delay Bound and a Finite Separation for Gaussian Sign Tests.* Preprint.

```bibtex
@unpublished{azadmanesh2026adaptive,
  author = {Azadmanesh, Matin},
  title  = {How Much Is Adaptive Measurement Order Worth? A General Delay Bound and a Finite Separation for {Gaussian} Sign Tests},
  year   = {2026},
  note   = {Preprint}
}
```

## License

The code (`experiments.py`) is released under the [MIT License](LICENSE).
The paper (`paper.tex` and `paper.pdf`) is released under the
[Creative Commons Attribution 4.0 International License (CC BY 4.0)](https://creativecommons.org/licenses/by/4.0/).
You may share and adapt it with credit to the author.
