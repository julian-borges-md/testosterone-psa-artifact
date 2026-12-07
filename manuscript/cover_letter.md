# Cover letter

Julian Yin Vieira Borges, MD, MS
Department of Computer Science, Boston University Metropolitan College
Boston, MA 02215, United States
jyborges@bu.edu | ORCID 0009-0001-9929-3135

7 December 2026

Dear Editors,

I am submitting "Testosterone Raises PSA Across the Physiological Range, with Implications for Detection Bias in Prostate Cancer" for consideration as an Original Article.

The problem the paper addresses is structural rather than endocrine. When a biomarker is simultaneously a downstream product of the exposure and the trigger for the diagnostic test, any genetic association with *diagnosed* disease is contaminated by detection, and the contamination is invisible to the usual instrument validity checks. Prostate specific antigen is such a biomarker: it is transcribed under direct androgen receptor control, and in screened populations it is what sends a man to biopsy. Testosterone and prostate cancer are therefore a clean instance of a general identification problem, and that is why I have written the paper the way I have.

The study separates detection from disease three ways, of increasing independence from the mediation assumptions.

First, a mediation decomposition. Conditioning on PSA reduces the direct effect of bioavailable testosterone on prostate cancer to an odds ratio of 1.04 (0.83 to 1.30), and between 32.5 and 50.2 per cent of the association is carried by the PSA channel. I report that as a range and an upper bound, not a point estimate, because the additivity the difference method needs is violated on these data at a case fraction of 0.564, and the manuscript shows the gap rather than asserting the conclusion.

Second, an ascertainment contrast that does not rest on those assumptions at all. If the association runs through PSA driven detection it must be larger where detection is PSA driven. PRACTICAL is a case control consortium whose cases are predominantly screen detected; FinnGen is registry ascertained in a population without an organised screening programme. The effect is larger in the screen detected source under all seven estimators, by 0.124 to 0.261 log odds, reaching conventional significance under the two most precise. This comparison was not prespecified and is reported as a consistency check rather than as a test.

Third, randomized evidence. In trials, testosterone therapy more than doubled prostate biopsies without increasing cancer.

The paper's other finding is a causal test of the androgen saturation model, which holds that prostatic androgen receptors are saturated at low serum testosterone so that variation in the normal range cannot reach the prostate. The model is widely cited in clinical guidance and had not been tested causally. Genetically higher bioavailable testosterone raises PSA by 0.085 natural log units per standard deviation, with intervals excluding the null in six of seven estimators. I am explicit about what that does and does not establish: a linear instrumental variable average over a population in which some men lie below a threshold is compatible with strict saturation, so the design bounds rather than locates a threshold and cannot falsify the model. The bound is informative, and the manuscript states it as a bound in its abstract, its Results and its limitations table.

This revision adds a calibration that I think will interest your reviewers, because it tests the genetic estimate against randomized data on a common scale rather than merely citing both. A twelve month placebo controlled trial reported a PSA rise of 0.47 ng/mL from a baseline of 1.14 against 0.06 from 1.25 on placebo. Converting the trial's testosterone concentrations onto the bioavailable scale with the Vermeulen equation, and the shift into standard deviations of the fitted male distribution, gives an implied slope of 0.188 to 0.081 natural log units per standard deviation across achieved on treatment concentrations of 400 to 600 ng/dL. The genetic interval contains it at 500 ng/dL and above. The achieved concentration is swept rather than assumed, because the source reports it as midnormal. Separately, and independent of that sweep, the trial baseline of 232 ng/dL is 8.04 nmol/L, at the upper bound of the 4 to 8 nmol/L saturation range, so the entire randomized PSA response occurred at and above the concentration beyond which strict saturation predicts none.

Two features of the apparatus may be relevant to how you assign review.

The reproducibility apparatus is adversarial rather than decorative. Hypotheses, priors and decision rules were time stamped before estimation. The public repository carries the harmonised variant level inputs, so every cell of the estimator matrices is recomputable offline without network access. Assertion modules re-derive every reported number and exit non-zero on disagreement, and one module exists only to prove the others can fail, by perturbing committed inputs and requiring each gate to report its own perturbation rather than merely to exit non-zero. Every estimator was cross validated against a published package on identical inputs; where that disagreed with my own code the published implementation was adopted and the change reported, including the two estimator counts it moved in the manuscript's favour.

The limitations carry the expected direction of bias for every methodological choice. Two constrain the conclusion most. The negative control intended to separate mediation from collider bias does not succeed: two of three controls are uninformative, an earlier reading that favoured mediation is withdrawn in the text, and a collider component cannot be excluded. And MR RAPS is unstable on this instrument set irrespective of implementation, returning 0.009, 0.088 and 0.176 under L2, Huber and Tukey losses, so every count resting on that row states the loss it depends on and the alternative under a different setting.

What the study does not show is stated as plainly. No public data set has enough fatal cases to test whether androgens affect lethal prostate cancer; an equivalence test within an odds ratio of 1.10 would need about 40,000 cases. That question is named as the priority for future work rather than answered here. Nor does the paper resolve the therapeutic question a clinician faces, and it says so.

The manuscript is original, is not under consideration elsewhere and has not been published previously. All data analysed are publicly available and no controlled access or patient identifiable data were used or redistributed. The analysis code is openly released under an MIT licence at tag v6.9, archived at https://doi.org/10.5281/zenodo.23485812. I have no conflicts of interest to declare and received no funding for this work. The completed STROBE-MR checklist accompanies the submission.

Thank you for considering this manuscript.

Yours sincerely,

Julian Yin Vieira Borges, MD, MS
