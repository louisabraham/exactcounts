Review

The remarks are mostly chronological but need to be propagated to the whole paper when applicable.
Edit directly the paper when possible. If I ask a question, add it to an answer pdf. Also summarize your edits in the answer pdf.
If a point is not clear, DO NOT GUESS. Ask me.
You can launch subagents to address more complex questions or to check that a global remark is fixed.

Abstract

- "cell" is not clear as term.
- too much emphasis on "one property" of this model
- no need to name the methods in the abstract, just give the improvements over the current SOTA
- remove the part "With one benchmark... with 3 levels"
- dont precise random sample of 400
- 25% is not clear: 25% of what
- add the percent where exact was doable with former and new method

Introduction

the contributions are:
1. improve the state of the art of algorithms for exact for a wide range of tests
2. collect a dataset
3. prove that
   1. monte carlo p-values are actually hurtful
   2. existing exact tools are actually often sufficient but not well known
   3. our new algorithms allow even more usage and fix the accuracy of even exact tools thanks to a careful implementation

Overall, more performant algorithms will improve usage of exact methods even when the existing were enough because scientists will not doubt that exact will work.

Remove the 3 paragraphs: one model, three ways to sum, a review of current practice.

In the intro, explain what the previous exact methods were.
Give the formulas of all the models and tests we analyse as well as the usual approximations (eg that work for large numbers, that assume continuity or monte carlo etc). Also map each test to the R and python packages and function.

2. One model for tests on counts -> rename to Unified mathematical framework

I don't like the term "cell", or you need to define it.

What is a rxc table with fixed margins? you need to introduce that concept before if it is needed.


"use this lemma with A two cells" -> what is A?

Add some basic explanation first about how the enumeration classically works with a recursion on the variables, how the full does n^(k-1) and how it is already optimized for (k-1)/2.

Table 1:
- no need for the "cells" column which corresponds to the law anyway.
- add columns about the existing approx tools, the complexity before and after


2.2
- is the margin common? or just a numerical trick here?
- is there a relationship between the separable convex property and submodularity? could we extend our techniques to more general submodular functions?
- I think we should include the definitions of the other tests, like the power 

fig 2: I think a is clear, but b and c are not. I would prefer some visualization of the recursion on the variables: how rows compresses the recursion of the last two Yi, two groups makes them meet, and chain stores a state to avoid the recursion. We should call two groups meet in the middle and chains dynamic programming. 

3. I don't like the title, rename to "Techniques for algorithmic improvement"

- Does the stated complexity depend on the value of the p-value? The dependence deserves to be included in the analysis.
- Make some preamble where you explain what the section is about, how the three techniques help, and what the conditions of each are. Explain the intuition that allows to have explicit formula for rows, that allows to divide the space for MITM and to store the state for DP.

Lemma 2: "each row meets" is very very unclear

you need to explain why each part is useful, and maybe state b before a: b is useful to optimize the recursion, and a is useful to eliminate the final recursion. Is b already used by Resin?

Implementation: there is a confusion between O(log n) and O(1) for a row. Also the term row is not ambiguous.

Do we sort the variables by probability? is it useful to reduce the size of the space? was it used by previous papers like Resin?

Theorem 1: explain clearly that we improve from rho^(k-1) by cutting the finlal recursion.

You can remove "The methods of Section 2.3" and prop 1, about the lower bound.


3.2 Does it use the convex property or just separable? This should be clearly stated.

No need for W_r, it just makes everything harder to read.
Before writing P(S), clearly decompose S as a product over A and B.

Do we really need to cite Horowitz and Sahni? Or is the MITM technique more general? how close is H&S in particular to our application?

3.3 
- you need to be more clear about the intuition, and clearly separate the exact DP on partial counts and the technique to provide bounds by discretizing the values (binning or bucketing, choose a term)
- Explain clearly what the DP is: how we add the variables one by one while updating a state.
- KS: recall D
- DP with binning: compare the complexity as function of the precision to the complexity of Monte Carlo
- integrate the adaptive technique of https://github.com/louisabraham/exactcounts/pull/1 and close the PR. I don't want a simple PR merge, I want a real integration.

3.4: that part is really not clear. I need a clear formula of what we are trying to compute and how we compute it. The paragraph is too much prose.


3.5
- be really clear about what we implement and which problems we solve or whether it's possible extensions
- small p-values: how do we sum the tail? do we do full enumeration? Loader is really not clear. That part need to be improved in writing.
- Certified bound: What is the chernoff inequality? Again really not clear you need to elaborate.

4. rename to something that explicitely says our tools are the fastest exact
be clear that table 4 is in the appendix

in table 4, put 2^23 explicitely, not the numerical value with +

5.1 a code path like `data/published_tests` has no place in an academical paper. Be careful about other similar paths in the paper.

- why do we draw only 400 papers? can you do more? Why 2025 and not 2026?
- field audits: why at most 6 per paper? is it the measured max or a cutoff? I don't want a cutoff and if it's measured I don't need the value.
- What is "to the last printed digit"? Can we also collect in the dataset whether they explicitely point to a method and quote the words they use?
- why 388?
- be explicit about the columns of our dataset

figure 4: Could you put some labels on the zones: "we are faster", "we are slower" and "tests where our tool passes while the previous SOTA does not" (improve those labels, do not use them verbatim)

I think for the problems we cannot solve exactly, it would be interesting to give some justification that since n is large the non finite methods work better in terms of precision?

5.3
- I would like some plot of the error as function of the problem size: I think for smaller problems the error will be larger
- typical tests: don't say "rarely". Unify the results, I don't want to be cut by data source. Would it make sense to report for p values larger than 1e-3 and smaller separately?
- ordered categories: I suppose you will now explain the Kolmogorov approx in the introduction

5.4
- record the methods from the paper to confirm when they give it that it's reallu reporting error.
- donwhat does Bagwell report? 
- when you cite SciPy methods, you should measure whether they are used in practice.
- When you say that X^2 gives different result than probability, this is interesting and requires a separate subsection with figures that measure the difference. Use that as an argument why improving the complexities will allow people to not limitate themselves.

6.

- the first paragraph "the same three ways to sum" is very llm like with jargon.
- 6.1 I think we should merge it with the section about DP techniques
- 6.2 this is very unclear you should elaborate and try to integrate with the rest of the paper.
- "SciPy's p value is smaller" -> what function? SciPy is a whole library it doesn't make any sense.
- I think we can drop 6.3 (the largest standardized count). Do you agree? It seems very anecdotic.

6.4: when yiou compare with montecarlo, you should state for both how the total complexity scales with the epsilon.

6.5 again you need to expand with formulas and comparison with other methods, or integrate with the rest of the applications.


7. Table 5 is a bad format, clearly write paragraphs for each test.
- recommandation 3 "check" is pretty obvious, remove.

8.
- remove large k
- small values is good
- proofs: I don't get it: the theorem doesn't clearly explain it's not proved. Try to prove the theorem. Don't put the limitation in the limits, put it in the theorem statement itself if we havent proved it.
- remove "review"
