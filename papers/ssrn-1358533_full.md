## Managing Diversification[1] 

## Attilio Meucci[2] 

attilio_meucci@symmys.com 

this version: September 27 2010 last version available at http://ssrn.com/abstract=1358533 

## Abstract 

We propose a unified, fully general methodology to analyze and act on diversification in any environment, including long-short trades in highly correlated markets with complex derivatives. First, we build the diversification distribution, i.e. the distribution of the uncorrelated bets in the portfolio that are consistent with the portfolio constraints. Next, we summarize the wealth of information provided by the diversification distribution into one single diversification index, the effective number of bets, based on the entropy of the diversification distribution. Then, we introduce the mean-diversification efficient frontier, a diversification approach to portfolio optimization. Finally, we describe how to perform mean-diversification optimization in practice in the presence of transaction and market impact costs, by only trading a few optimally chosen securities. Fully documented code illustrating our approach can be downloaded from http://www.mathworks.com/matlabcentral/fileexchange/23271. 

## JEL Classification: C1, G11 

Keywords: entropy, mean-diversification frontier, transaction costs, market impact, selection heuristics, systematic risk, idiosyncratic risk, principal component analysis, principal portfolios, r-square, risk contributions, random matrix theory, relative-value strategy, market-neutral strategy, bond immunization, long-short equity pairs. 

> 1 This article is published as Meucci, A. (2009) "Managing Diversification", Risk, 22, 5, p. 74-79 

> 2 The author is grateful to Gianluca Fusai, Sridhar Gollamudi, Paolo Brandimarte, Thomas Deuker, Harvey Stein and two anonymous referees for their helpful feedback 

1 

Electronic copy available at: ht ps: /ssrn.com/abstract=1358533Electronic copy available at: h **t** tp:/ **/** ssrn.com/abstract=1358533 

## 1 Introduction 

The qualitative definition of diversification is very clear to portfolio managers: a portfolio is well-diversified if it is not heavily exposed to individual shocks. 

Oddly enough, there exists no broadly accepted, unique, satisfactory methodology to precisely quantify and manage diversification. Commonly used measures of diversification include the percentage of risk explained by the systematic factors in a systematic-plus-idiosyncratic factor model; the difference between the weighted sum of the volatilities of each position and the total portfolio volatility; the Herfindal index and related measures based on portfolio weights. In addition to not applying in full generality in any market and with arbitrary positions, none of those measures highlights where diversification, or the lack thereof, arises in a given portfolio. We refer the reader to Meucci (2010) for a review and a discussion. 

The contributions of this article are fourfold. First, instead of focusing on one single diversification number, we introduce the diversification distribution, a tool to analyze the fine structure of a portfolio’s concentration profile in fully general markets and with fully general long-short positions. Second, we introduce the effective number of uncorrelated bets, an actionable index of diversification based on the entropy of the diversification distribution. Third, we introduce the mean-diversification frontier, a quantitative framework to manage the trade-off between the expected return and the effective number of uncorrelated bets. Fourth, we provide an efficient algorithm to implement in practice meandiversification optimization in the presence of impact and transaction costs, by trading only a few securities. 

To achieve the above, we first express a generic portfolio in terms of the exposures to uncorrelated sources of risk. The most natural choice for such sources are the principal components, but these might not be manageable in constrained portfolios: therefore we generalize the principal components to the conditional principal portfolios, whose volatilities fully describe the concentration profile of the trader’s positions. Then we interpret these volatilities as a set of probability masses, the diversification distribution. The dispersion of this distribution, as measured by its entropy, becomes a summary index of diversification with a very natural interpretation, namely the effective number of uncorrelated bets in the portfolio. Finally, with this index we build the mean-diversification efficient frontier, which quantifies precisely the trade-off between expected returns, transaction and impact costs, and diversification. 

In Section 2 we motivate and construct the diversification distribution, which is the foundation of diversification analysis. In Section 3 we introduce the entropy-based diversification index and use it to tackle diversification management. We illustrate our approach by means of practical examples throughout. Several technical results are thoroughly discussed in the appendix. A fully documented implementation of our approach can be downloaded from http://www.mathworks.com/matlabcentral/fileexchange/23271. 

2 

Electronic copy available at: ht ps: /ssrn.com/abstract=1358533Electronic copy available at: h **t** tp:/ **/** ssrn.com/abstract=1358533 

## 2 Diversification analysis 

Consider a generic market of N securities. We denote the returns of these securities over the given investment horizon by the N -dimensional vector R. We represent a generic portfolio in this market by the vector w of the weights of each security. The return Rw on the portfolio reads: 

**==> picture [198 x 11] intentionally omitted <==**

## 2.1 Total risk analysis 

Since the pathbreaking work of Markowitz (1952), measuring risk in terms of variance has become standard practice in the financial industry. In uncorrelated markets the individual securities in a generic portfolio (1) constitute additive sources of risk: 

**==> picture [237 x 30] intentionally omitted <==**

Therefore in uncorrelated markets maximum diversification corresponds to equal variance-adjusted weights. 

In correlated markets this is not the case: for instance, a duration-weighted portfolio which is long each node of a government curve is fully concentrated on the curve shifts, see Litterman and Scheinkman (1991) and Appendix A.3 for all the details. However, although the securities in the market are correlated, it is always possible to determine sources of risk that are uncorrelated, and therefore additive. 

The most natural choice of uncorrelated risk sources is provided by the principal component decomposition of the returns covariance Σ: 

**==> picture [198 x 12] intentionally omitted <==**

In this expression the diagonal matrix Λ ≡ diag (λ1, . . . , λN ) contains the eigenvalues of Σ, sorted in decreasing order, and the columns of the matrix E ≡ (e1, . . . , eN ) are the respective eigenvectors. The eigenvectors define a set of N uncorrelated portfolios, the principal portfolios, whose returns R[e] ≡ E[−][1] R are decreasingly responsible for the randomness in the market. Indeed, the eigenvalues Λ correspond to the variances of these uncorrelated portfolios. 

In Figure 1 we display the geometrical interpretation of the decomposition (3): the eigenvectors e1, . . . , eN , i.e. the principal portfolios, are the directions of the principal axes of an ellipsoid; and the square root of the eigenvalues ~~√~~ λ1, . . . , ~~[√]~~ λN , i.e. the volatilities of the principal portfolios, are the length of these axes, refer to Meucci (2005) for further details. We emphasize that the decomposition (3), which is the heart of the analysis to follow, holds for any market with a well-defined covariance, and not necessarily for normal markets only. For instance, the market in Figure 1 is log-normal as in Black and Scholes (1973), but the same interpretation holds also for non-parametric distributions, 

3 

Electronic copy available at: ht ps: /ssrn.com/abstract=1358533Electronic copy available at: h **t** tp:/ **/** ssrn.com/abstract=1358533 

**==> picture [302 x 212] intentionally omitted <==**

**----- Start of picture text -----**<br>
principal portfolio 1<br>principal portfolio 2<br>λ<br>λ 1<br>2<br>[e] 2 [e] 1<br>security 1 return<br>security 2 return<br>**----- End of picture text -----**<br>


Figure 1: Geometric interpretation of principal component analysis 

or for t-distributed markets, possibly skewed, where no two portfolios are ever independent, etc. 

A generic portfolio can be seen either as a combination of the original securities with weights w as in (1), or as a combination of the uncorrelated principal portfolios with weights we ≡ E[−][1] w, see also Partovi and Caputo (2004). In terms of the latter we can introduce the variance concentration curve 

**==> picture [233 x 12] intentionally omitted <==**

The generic entry vn of this concentration curve represents the variance due to the n-th principal portfolio: much like (2), since the principal portfolios are uncorrelated, the total portfolio variance is the sum of these terms: 

**==> picture [215 x 30] intentionally omitted <==**

Equivalently, we can consider the volatility concentration curve 

**==> picture [241 x 25] intentionally omitted <==**

The volatility concentration curve does not simply represent a normalized decomposition of the variance concentration: as we prove in Appendix A.1, (6) represents the decomposition of volatility or tracking error into the contributions from each principal portfolio as in Litterman (1996). 

4 

Electronic copy available at: https://ssrn.com/abstract=1358533 

Finally, we can normalize the variance and the volatility concentration curves further into the diversification distribution: 

**==> picture [243 x 25] intentionally omitted <==**

This is not simply a percentage version of the variance and the volatility concentration curves: as we show in Appendix A.2, the generic term pn equals the r-square from a regression of the total portfolio return on the n-th principal portfolio. 

This approach generalizes to correlated markets the methodology in Meucci (2007). We emphasize that the above analysis also applies to management against a benchmark with weights b. Indeed, it suffices to replace the portfolio weights with the vector of the relative bets 

**==> picture [200 x 11] intentionally omitted <==**

Then (6) becomes the tracking error concentration curve and (7) becomes the relative diversification distribution. 

**==> picture [302 x 192] intentionally omitted <==**

**----- Start of picture text -----**<br>
Relativ ee x p o s u reexp osur es to principal portfolioss  t o  p r in cip al p o r tf o lio s<br>0.1<br>0<br>- 0.1<br>- 0.2<br>5 10 1 5 20 25 30<br>vo lat ilitie s  o f p r in cip al p o rt fo lio s<br>0.4 Vo latilities of pr incipal portfolio s<br>0.2<br>0<br>5 10 1 5 20 25 30<br>Tracking error concentr ationT E c o n tr ib u tio n s<br>0.015<br>0 .01<br>0.005<br>0<br>5 10 1 5 20 25 30<br>**----- End of picture text -----**<br>


Figure 2: Diversification profile relative to a benchmark 

To illustrate, we consider a simplified market of N ≡ 30 liquid mid-cap stocks in the Russel 3000 index. We assume that the manager tracks a benchmark in the same stocks with weights proportional to their market capitalization. We estimate the covariance matrix of the returns Σ by exponential smoothing daily observations. Then we analyze the relative diversification of the equallyweighted portfolio w ≡ 1/N , which generates a tracking error of 1.89%. The 

5 

Electronic copy available at: https://ssrn.com/abstract=1358533 

top plot in Figure 2 reports the relative exposures to the principal portfolios we ≡ E[−][1] (w − b); the middle plot reports the volatilities ~~[√]~~ λ1, . . . , ~~[√]~~ λN of the principal portfolios; the bottom plot displays the tracking error concentration curve. Notice how the exposure to the sixth principal portfolio is rather large and so is its contribution to the tracking error. 

## 2.2 Conditional risk analysis 

The first entry in the volatility or tracking error concentration curve (6) represents the exposure to the first principal portfolio, which represents the overall market. 

Consider a portfolio of stocks in the same sector. As we show in Appendix A.4, the budget constraint fully determines the exposure to the overall market, but it has no effect on the exposure to the remaining principal portfolios. Since the market is the leading source of risk, the overall diversification level might be poor, but the manager might still be doing a great job at diversifying away the portion of risk under his control. In order to analyze this actionable portion of diversification, the manager simply renormalizes the remaining entries in the distribution: 

**==> picture [256 x 24] intentionally omitted <==**

Now, consider an investment in government bonds. Again, the budget constraint creates exposure to the overall market. However, as we show in Appendix A.3, unless the portfolio is duration-weighted, the budget constraint strongly influences but does not fully determine the exposure to the market. Furthermore, the budget constraint also has an effect on the exposures to the remaining principal portfolios. Therefore, a simple analysis such as (9) is no longer viable. 

More in general, portfolios can be subject to a number of constraints that only allow for specific rebalancing directions. Alternatively, managers can wish to zoom into the fine structure of diversification along specific rebalancing directions that are not imposed by constraints, but rather by their personal choice. We represent the free directions for the rebalancing vector ∆w through an implicit equation 

**==> picture [196 x 11] intentionally omitted <==**

where A is a conformable K ×N matrix whose each row represents a constraint. 

The formulation (10) covers a variety of situations. For instance, the budget constraint reads 1[0] w ≡ 1 and thus the respective row in A is a vector of ones; a constant-delta exposure constraint to a given underlying implies that the respective row in A are the securities’ sensitivities to the chosen underlying; in a fund of funds, where the manager cannot rebalance within the funds, A includes the null space of the funds’ weights. 

The formulation (10) also covers any rebalancing restriction on which the manager intends to condition the analysis, regardless of actual investment constraints. For instance, if we are analyzing a single-currency equity portfolio 

6 

Electronic copy available at: https://ssrn.com/abstract=1358533 

using a multi-region, multi-asset covariance matrix, we do not wish to consider the additional securities as potential investment possibilities: then A includes the rows of the identity matrix corresponding to those securities. Also, one might be skeptical about the statistical significance of the eigendirections relative to the smallest eigenvalues, as purported by random matrix theory, see e.g. Potters, Bouchaud, and Laloux (2005): in this case A would include the suspicious eigenvectors, because reallocating those portfolios would not make statistical sense. 

**==> picture [302 x 192] intentionally omitted <==**

**----- Start of picture text -----**<br>
feasible reallocations<br>A ∆ w ≡ 0<br>feasible set<br>curren t portfo lio<br>conditional principal portfolios<br>(uncorrelated co mplements)<br>wN<br>w 2<br>w 1<br>conditional principal portfolios<br>(uncorrelated feasible reallocations)<br>**----- End of picture text -----**<br>


Figure 3: Conditional principal portfolios 

Finally, (10) also covers non-linear constraints locally, by considering the space tangent to the constraint set, see Figure 3. For instance, a constraint on the value-at-risk corresponds to a row in A which equals − E {R[0] | − w[0] R ≡ γ}, where γ denotes the desired target VaR: this follows from a notable result in Hallerbach (2003) and Gourieroux, Laurent, and Scaillet (2000), see Appendix A.5. 

To analyze diversification in this context, instead of the standard principal portfolios (3), we decompose risk onto N conditional principal portfolios. Similarly to the standard principal portfolios, these are uncorrelated portfolios that are decreasingly responsible for the randomness in the market. However the conditional principal portfolios are adapted to the rebalancing constraints. More precisely, first we define recursively for n = K + 1, . . . , N the portfolios that span the feasible reallocations 

**==> picture [294 x 46] intentionally omitted <==**

7 

Electronic copy available at: https://ssrn.com/abstract=1358533 

see also Figure 3. If A is empty, this process generates the standard principal portfolios (3). For general matrices A, the solutions eK+1, . . . , eN still represent combinations of securities that are mutually uncorrelated and decreasingly responsible for the randomness in the market. However, the conditional principal portfolios are adapted to the desired directions (10), in that they can be freely added to the current allocation. Indeed, it is immediate to verify that a generic re-allocation ∆w ≡ αK+1eK+1 + · · · + αN eN satisfies (10) for arbitrary coefficients α. Next, we complement the above set of feasible reallocations to span the whole market. Hence, we define recursively for n = 1, . . . , K the following uncorrelated portfolios, which are decreasingly responsible for the randomness in the inaccessible directions 

**==> picture [282 x 33] intentionally omitted <==**

We refer the reader to Appendix A.6 for the computation of (11)-(12), which 

only involves iterations of standard principal component analysis. 

By collecting the conditional principal portfolios in a matrix E ≡ (e1, . . . , eN ), we can express the returns covariance in the same format as (3) 

**==> picture [198 x 11] intentionally omitted <==**

In this expression Λ is a diagonal matrix whose non-zero entries represent the variances of the conditional principal portfolios: 

**==> picture [245 x 12] intentionally omitted <==**

In Figure 4 we display the typical pattern of the generalized spectrum (14). 

Proceeding as in the unconditional case, we can represent a generic allocation w equivalently as a linear combination of the conditional principal portfolios with weights 

**==> picture [198 x 13] intentionally omitted <==**

The total portfolio variance is the sum of the contributions from the conditional principal portfolios, since these are uncorrelated: 

**==> picture [222 x 30] intentionally omitted <==**

The conditioning equations (10) take on a very simple form in the new coordie nates (15): indeed, the first K entries of w cannot be altered. Therefore instead of (7) we focus on the conditional diversification distribution 

**==> picture [274 x 29] intentionally omitted <==**

8 

Electronic copy available at: https://ssrn.com/abstract=1358533 

**==> picture [302 x 172] intentionally omitted <==**

**----- Start of picture text -----**<br>
0.4 5<br>0 .4<br>0.3 5<br>c ons tra in ed<br>0 .3<br>unc ons tra ined<br>0.2 5<br>0 .2<br>0.1 5<br>0 .1<br>0.0 5<br>0<br>0 10 20 3 0 4 0 5 0 60<br>princ ip al portf olio #<br>principal variance<br>**----- End of picture text -----**<br>


Figure 4: Generalized PCA spectrum: variances of conditional principal portfolios 

where the notation emphasizes that the conditioning is enforced by the matrix A in (10). 

It is easy to check that if the rows of A represent some unconditional principal portfolios then conditional and unconditional principal portfolios coincide. This is the case in the single-sector stock market with the budget constraint, where indeed A ≡ 1[0] and, as shown in Appendix A.4, 1 is a principal portfolio: then the conditional analysis pn|1[0] in (17) is equivalent to the simple adjustment to the unconditional analysis (9). 

The conditional diversification distribution provides a clear picture of the diversification structure of a portfolio when only specific rebalancing directions are allowed: by controlling the terms of this distribution the manager can efficiently manage diversification, hedging or leveraging the conditional principal portfolios based on his views on the market. 

As in the unconditional case, the above conditional analysis also applies to management against a benchmark with weights b: by replacing as in (8) the portfolio weights with the vector of the relative bets, (17) yields the relative conditional diversification distribution. 

To illustrate, we consider our example of thirty liquid mid-cap stocks in the Russel 3000 index managed against a thirty-stock benchmark. First of all, we compute the relative diversification profile as it follows from conditioning the large 3000×3000 global matrix to only allow for trades in those thirty liquid stocks. As expected, the result is the same as the analysis in Figure 2. 

Then we compute and display in Figure 5 the relative diversification profile that follows from further conditioning the analysis on the budget constraint. The load is now more evenly spread on two principal portfolios. Depending on 

9 

Electronic copy available at: https://ssrn.com/abstract=1358533 

**==> picture [302 x 192] intentionally omitted <==**

**----- Start of picture text -----**<br>
Relativ e exp osur es to principal pe xpos ur es  to principal port foliosrtfolios<br>0.1<br>0<br>- 0.1<br>- 0.2<br>5 10 15 20 25<br>volatilitie s  of principal portfolios<br>0.4 Vo latilities of pr incipal portfolio s<br>0.2<br>0<br>5 10 15 20 25<br>R elative d iversification distrib utionTE contr ibutions<br>1<br>0.015<br>0.01<br>0.005<br>00<br>5 10 15 20 25<br>**----- End of picture text -----**<br>


Figure 5: Diversification relative to a benchmark under budget constraint 

his views on the market, the portfolio manager can proceed to either hedge these risks or to increase these exposures by means of a parsimonious set of trades as discussed further below. 

## 3 Diversification management 

Both the simple unconditional diversification distribution (7) and the conditional diversification distribution (17), whether absolute or relative to a benchmark, are always defined, are always positive and always add up to one. Therefore the diversification distribution can be interpreted as a set of probability masses associated with the principal portfolios. 

The shape of the ensuing probability density provides a clear picture of the level of diversification of a given allocation: for a well-diversified portfolio the probability masses pn are approximately equal and thus the diversification distribution is close to uniform; on the other hand, if the portfolio is concentrated in a specific conditional principal direction, the diversification distribution displays a sharp peak. 

Therefore portfolio diversification can be represented as in Meucci (2007) by the dispersion of the diversification distribution, as summarized by its entropy, or equivalently by its exponential: 

**==> picture [245 x 31] intentionally omitted <==**

where the unconditional case corresponds to K = 0. 

10 

Electronic copy available at: https://ssrn.com/abstract=1358533 

The interpretation of NEnt is very intuitive. Indeed, it is easy to verify that NEnt = 1 in fully concentrated positions, i.e. when all the risk is completely due to one single principal portfolio. On the other hand, NEnt achieves its maximum value N − K in portfolios whose risk is homogeneously spread among the N − K available principal portfolios. In other words, NEnt represents the true number of uncorrelated bets in a fully general, potentially long-short, portfolio in a fully general market. 

We remark that (18) is not the only measure of diversification based on entropy. However, other definitions such as Bera and Park (2004) act on the portfolio weights, and thus do not account for the volatilities and the correlations in the market. Also, (18) is not the only measure based on principal component analysis, see Rudin and Morgan (2006). However, the latter does not identify the causes of concentration. We discuss these and more related issues in Meucci (2010). 

To illustrate, we consider our example of an equally weighted portfolio of N ≡ 30 liquid mid-cap stocks benchmarked to a market-capitalization weighted index of the same stocks. 

We focus on the unconditional diversification number, i.e. K ≡ 0 in (18). Since the portfolio is managed against a benchmark we consider the relative diversification analysis, which corresponds to replacing in the construction of the index (18) the relative bets whenever the portfolio weights appear, as specified by (8). The result is NEnt ≈ 5.5 effective relative bets, which is consistent with the bottom plot in Figure 2, see also Figure 6. 

In order to optimize diversification, portfolio managers can compute the frontier 

**==> picture [226 x 26] intentionally omitted <==**

where µ denotes the estimated expected returns and C is a set of investment constraints. The parameter ϕ spans the set £ϕ, ϕ¤ where 

**==> picture [234 x 40] intentionally omitted <==**

When ϕ in (19) is close to ϕ diversification is the main concern, whereas as ϕ in (19) approaches ϕ the focus shifts on the expected returns. 

For example, we consider our market of N ≡ 30 liquid stocks where as above NEnt in (19) is the unconditional number of relative bets. We set the expected returns µ using a risk-premium argument as µ ≡ 0.5σ, where σ are the square roots of the diagonal elements of Σ. We assume that stock weights are bounded between −10% and 100%. 

11 

Electronic copy available at: https://ssrn.com/abstract=1358533 

**==> picture [302 x 192] intentionally omitted <==**

**----- Start of picture text -----**<br>
1 r elat ive w eigh ts<br>0.5 relat ive bets<br>0<br>- 0.5 5 10 15 20 25 30<br>0.2 1 d iver sif icatio n d istr ib utio n<br>0.80.6 divers ification distribution 0.2 re lative  we ight s<br>0.4 0.1 re lativ e bets<br>0.15 0.2 0<br>0 5 10 15 20 25 30 -0.1<br>-0.2 5 10 15 20 2 5 30<br>0.1 0.81 diversifica tion dis tributiodive r sifica tion  dis tr ibu tion n<br>0.6<br>0.4<br>0.05 0.2<br>0 5 10 15 20 2 5 30<br>current portfolio<br>0<br>-0.05<br>0 5 10 15 20 25 30<br>effective n umber of bets number of effective bets<br>expected value expected return<br>**----- End of picture text -----**<br>


Figure 6: Mean-diversification efficient frontier 

As we see in Figure 6, for small values of ϕ long-short positions alternate to increase diversification: the relative diversification distribution is highly uniform and the number of effective uncorrelated relative bets NEnt approaches thirty, i.e. the number of securities in this market. On the other hand, for large values of ϕ the relative diversification distribution concentrates on very few effective bets with higher expected returns: notice how the interplay of positions and correlations heavily concentrates risk, although the relative bets appear to be rather distributed. Also notice that the current equally weighted allocation is heavily suboptimal. 

In practice, the expected returns should be adjusted for transaction and impact cost 

**==> picture [233 x 11] intentionally omitted <==**

where T is an empirically fitted function of the current allocation wcur and the target portfolio w, see e.g. Torre and Ferrari (1999) and Almgren, Thum, Hauptmann, and Li (2005). Since T is a discontinuous function of the weights, and thus it is not even convex, the diversification frontier cannot be computed exactly, because the optimization (19)-(22) can be solved numerically only in trivially small markets. Furthermore, it is operationally impractical to monitor the progress of a large number of trades. 

Instead, it is better to pursue a parsimonious reallocation that gives rise to the largest possible increase in the mean-diversification trade-off with only a small number of trades. The exact combinatorial search for the best combination of trades is unfeasible, but it can be replaced by a recursive-acceptance selection algorithm, which converges in a matter of seconds. Intuitively, this routine adds 

12 

Electronic copy available at: https://ssrn.com/abstract=1358533 

the best "team player" one at a time from among all the securities available in the market. Each time a player is tested, the optimization (19)-(22) runs on a very small number of variables and thus it can be solved. We discuss all the details of this algorithm in Appendix A.7. 

**==> picture [302 x 192] intentionally omitted <==**

**----- Start of picture text -----**<br>
effective nu mber of relative bets<br>15 0<br>10 0<br>5 0<br>0<br>10 2 3 4 5 6 7 8 9 10 trade s<br>0.0 5 expected outp erformanc e<br>0.0 4 tra nsaction costs<br>0.0 3 net<br>0.0 2<br>0.0 1<br>0<br>01 2 3 4 5 6 7 8 9 10 trades<br>#  o f t ra d e s<br>ent<br>N<br>µ<br>**----- End of picture text -----**<br>


Figure 7: Mean-entropy trade-off management with few trades 

To illustrate, we consider a mutual fund benchmarked to the full Russel 3000 index. Again, we consider NEnt in (19) to be the unconditional number of relative bets. We assume a transaction cost model 

**==> picture [252 x 30] intentionally omitted <==**

where wcur denotes the current equally weighted portfolio and 

**==> picture [255 x 36] intentionally omitted <==**

In this expression ζ ≈ 1.5 and the security-specific coefficients αn, βn and γn are fitted empirically, refer to the above references for the rationale behind this specification. Notice the discontinuity in the origin, which makes (19)-(22) intractable with standard optimization techniques. 

Instead, we run our optimization routine and we display in Figure 7 the results. The current equally weighed portfolio gives rise to only NEnt ≈ 9 effective relative bets and less than 1% expected return over the benchmark. Given the 

13 

Electronic copy available at: https://ssrn.com/abstract=1358533 

budget constraint, the minimum number of trades allowed is two. With only two trades the number of effective relative bets jumps to NEnt ≈ 110. Three trades marginally increase both diversification and expected outperformance. With four trades, a dramatic improvement of expected outperformance is achieved at the expense of a little diversification. Adding trades beyond this point is not advisable. 

## References 

- Almgren, R., C. Thum, E. Hauptmann, and H. Li, 2005, Equity market impact, Risk Magazine 18, 57—62. 

- Bera, A. K., and S. Y. Park, 2004, Optimal portfolio diversification using maximum entropy, Working Paper. 

- Black, F., and M. S. Scholes, 1973, The pricing of options and corporate liabilities, Journal of Political Economy 81, 637—654. 

- Gourieroux, C., J. P. Laurent, and O. Scaillet, 2000, Sensitivity analysis of values at risk, Journal of Empirical Finance 7, 225—245. 

- Hallerbach, W., 2003, Decomposing portfolio value-at-risk: A general analysis, Journal of Risk 5, 1—18. 

- Litterman, R., 1996, Hot spots and hedges, Goldman Sachs and Co., Risk Management Series. , and J. Scheinkman, 1991, Common factors affecting bond returns, 

- Journal of Fixed Income 1, 54—61. 

- Markowitz, H. M., 1952, Portfolio selection, Journal of Finance 7, 77—91. 

- Meucci, A., 2005, Risk and Asset Allocation (Springer). 

   - , 2007, Idiosyncratic portfolio risk in non-normal markets, Lehman Pub- 

   - lications. 

   - , 2010, Review of diversification measures, Working Paper Available at 

   - http://ssrn.com/abstract=1681125. 

- Partovi, M. H., and M. Caputo, 2004, Principal portfolios: Recasting the efficient frontier, Economics Bulletin 7, 1—10. 

- Potters, M., J. P. Bouchaud, and L. Laloux, 2005, Financial applications of random matrix theory: Old laces and new pieces, arXiv:physics 0507111v1. 

- Rudin, M., and J. S. Morgan, 2006, A portfolio diversification index, Journal of Portfolio Management 32, 81—89. 

- Torre, N.G., and M.J. Ferrari, 1999, Barra - the market impact model, Barra Research Insights. 

14 

Electronic copy available at: https://ssrn.com/abstract=1358533 

## A Appendix 

In this appendix we report results and computations that can be skipped at first reading. 

## A.1 Volatility concentration curve as contributions to risk 

Assume 

**==> picture [209 x 30] intentionally omitted <==**

Then 

**==> picture [264 x 50] intentionally omitted <==**

e Now recall that R[e] 1, . . . , R[e] N are uncorrelated, or Cov R ≡ Λ, a diagonal n o matrix. Then: 

**==> picture [223 x 25] intentionally omitted <==**

## A.2 R-square as contributions to risk 

Consider a generic sub-set N ≡{n1, . . . , nK} of the uncorrelated portfolios. Consider the following representation of the portfolio return: 

**==> picture [239 x 25] intentionally omitted <==**

e where R[e] 1, . . . , R[e] N are uncorrelated, or Cov R ≡ Λ, a diagonal matrix. The n o r-square of the regression of Rw on the returns R[e] n1, . . . , R[e] nK reads: 

**==> picture [291 x 75] intentionally omitted <==**

Using (27) we obtain: 

**==> picture [252 x 58] intentionally omitted <==**

**==> picture [11 x 8] intentionally omitted <==**

Electronic copy available at: https://ssrn.com/abstract=1358533 

Using the definition (7) we obtain: 

**==> picture [201 x 23] intentionally omitted <==**

## A.3 Exposure management in the bond market 

Consider the government bond market. The return of the generic n-th bond reads 

**==> picture [206 x 11] intentionally omitted <==**

where dn is the duration and ∆yn the change in the respective yield to maturity over the investment horizon. 

We introduce the duration-adjusted weights 

**==> picture [194 x 20] intentionally omitted <==**

where γ is defined by 

**==> picture [199 x 29] intentionally omitted <==**

The weights (33) add up to one and provide direct exposure to the market. Indeed, consider the PCA decomposition of the yield curve 

**==> picture [216 x 12] intentionally omitted <==**

where G ≡ (g1, . . . , gN ) is the eigenvector matrix and Γ is the diagonal matrix of the eigenvalues. Then as in Litterman and Scheinkman (1991) we obtain 

**==> picture [196 x 24] intentionally omitted <==**

We can express the curve changes as 

**==> picture [247 x 11] intentionally omitted <==**

where the factors are as 

**==> picture [198 x 12] intentionally omitted <==**

Then 

**==> picture [318 x 67] intentionally omitted <==**

In other words, the portfolio is fully exposed to the market, i.e. F1, but it is not exposed to the other factors. However this is only true for the specific duration-weighted allocation (33). 

16 

Electronic copy available at: https://ssrn.com/abstract=1358533 

## A.4 Exposure management in the stock market 

Consider the equity market. Assume a one-factor model 

**==> picture [205 x 11] intentionally omitted <==**

where 

**==> picture [210 x 11] intentionally omitted <==**

and 

**==> picture [193 x 12] intentionally omitted <==**

Select stocks in the same sector, in such a way that 

**==> picture [190 x 11] intentionally omitted <==**

for a suitable scalar β. Then the covariance matrix reads 

**==> picture [244 x 27] intentionally omitted <==**

and 1 is an eigenvector: 

**==> picture [232 x 28] intentionally omitted <==**

Furthermore, notice that 1 is the leading eigenvector. Indeed, by construction, the leading eigenvector satisfies 

**==> picture [261 x 115] intentionally omitted <==**

Therefore 

**==> picture [268 x 41] intentionally omitted <==**

In other words the budget constraint fully determines the exposure to the first factor and has no effect on the remaining factors. 

17 

Electronic copy available at: https://ssrn.com/abstract=1358533 

## A.5 Tangent space of constraint set 

Consider a generic non-linear constraint 

**==> picture [195 x 11] intentionally omitted <==**

Differentiating this expression we obtain 

**==> picture [213 x 23] intentionally omitted <==**

which locally is in the format (10) for 

**==> picture [201 x 23] intentionally omitted <==**

For instance, consider the VaR constraint 

**==> picture [211 x 11] intentionally omitted <==**

Differentiating this expression we obtain locally 

**==> picture [221 x 22] intentionally omitted <==**

Using a result in Hallerbach (2003) and Gourieroux, Laurent, and Scaillet (2000), we can write 

**==> picture [249 x 22] intentionally omitted <==**

which yields the expression in the main text. 

## A.6 Computation of conditional principal portfolios 

Both (11) and (12) can be written as 

**==> picture [231 x 33] intentionally omitted <==**

where kek[2] ≡ e[0] e and B is a conformable matrix. In particular, for (11) 

**==> picture [215 x 55] intentionally omitted <==**

18 

Electronic copy available at: https://ssrn.com/abstract=1358533 

and for (12) 

**==> picture [215 x 85] intentionally omitted <==**

Therefore, we focus on the solution of the general formulation (54). Define the Lagrangian 

**==> picture [242 x 11] intentionally omitted <==**

The order conditions read 

**==> picture [236 x 22] intentionally omitted <==**

which implies 

**==> picture [258 x 36] intentionally omitted <==**

Hence 

**==> picture [219 x 15] intentionally omitted <==**

Substituting this in (58) we obtain 

**==> picture [246 x 15] intentionally omitted <==**

which shows that e[∗] in (54) is an eigenvector of PΣ where 

**==> picture [224 x 15] intentionally omitted <==**

i.e. it solves 

or 

**==> picture [227 x 96] intentionally omitted <==**

Now consider the problem 

Since PΣP[0] is symmetric, it admits a basis of orthogonal eigenvectors. In b particular e satisfies 

**==> picture [202 x 12] intentionally omitted <==**

**==> picture [11 x 8] intentionally omitted <==**

Electronic copy available at: https://ssrn.com/abstract=1358533 

where λ is the maximum eigenvalue. Notice that P as defined in (62) is symmetric 

**==> picture [189 x 12] intentionally omitted <==**

and idempotent 

**==> picture [222 x 12] intentionally omitted <==**

Hence, first of all 

**==> picture [289 x 48] intentionally omitted <==**

In other words, Pbe is an eigenvector of PΣP[0] relative to the eigenvalue λ. but so is be, see (66). Since the eigenspace relative to a (unique) eigenvalue is unique it follows 

**==> picture [193 x 11] intentionally omitted <==**

for a suitable scalar γ. Second, we verify 

**==> picture [299 x 28] intentionally omitted <==**

In other words, Pbe is an eigenvector of PΣ relative to the eigenvalue λ. From (70) this implies that be is an eigenvector of PΣ relative to the eigenvalue λ. Given the normalization kek ≡ 1, this means that be, as defined in (65) also solves 

**==> picture [221 x 19] intentionally omitted <==**

By comparing this with (64) it follows that be ≡ e[∗] . The good feature of formulation (65) is that the matrix PΣP[0] is symmetric, and thus the formula represent the standard principal component analysis of a (not strictly) positive and symmetric matrix. 

## A.7 Trading selection algorithm 

Suppose that we want to trade only M of the N securities, where M has to be larger than the number of portfolio constraints K. 

First we introduce the set IM[N][of][all][the][possible][trade][combinations][for][a] given number M of trades. Suppose that we have identified an M -dimensional potential combination of indices to trade IM ∈IM[N][.] 

For instance, for M ≡ 2 trades and N ≡ 3 securities in the market, the set of all the possible combinations of tradable securities reads: 

**==> picture [232 x 12] intentionally omitted <==**

20 

Electronic copy available at: https://ssrn.com/abstract=1358533 

and a possible combination would be, say, 

**==> picture [201 x 11] intentionally omitted <==**

We impose that transactions can only occur on those securities by enforcing 

**==> picture [201 x 11] intentionally omitted <==**

where x is a yet-to-be defined M -dimensional vector of decision variables and SIM is the N × M selection matrix for the trade index I. 

In our example we have 

**==> picture [218 x 37] intentionally omitted <==**

which ensures through (75) that only the first and the third entry of w can change. 

From (19) the actual amount to trade in the M securities indexed by IM reads 

**==> picture [286 x 48] intentionally omitted <==**

where 

**==> picture [240 x 45] intentionally omitted <==**

This corresponds to the following optimal mean-diversification trade-off, which measures the goodness of trading the securities in IM : 

**==> picture [306 x 19] intentionally omitted <==**

Notice that, regardless the number of securities N in the portfolio, the optimization (77) is performed on the low-dimension vector x and thus this computation is very fast. In other words, the computation of (81), which represents the goodness of a generic index IM is not a concern. 

The amount (77) is optimal when the M securities indexed by IM are traded. In order to find the best M -security trade we need to search through all possible combinations 

**==> picture [225 x 22] intentionally omitted <==**

21 

Electronic copy available at: https://ssrn.com/abstract=1358533 

The optimal trade then follows from (77). Furthermore, since the best number of trades M is typically unknown a priory, one should compute the optimal as a function of the number of trades 

**==> picture [231 x 19] intentionally omitted <==**

where M denotes the minimum possible number of trades, and stop at the number of trades M such that the marginal advantage of an extra trade becomes negligible. 

However the combinatorial search (82) repeated as in(83) cannot be performed in practice, as the number of combinations to consider becomes quickly intractably large: indeed, the set IM[N][contains][M][!][/][ (][M][!][ −][(][N][−][M][)!)][combina-] tions, a formidable number even for relatively small M when N is of the order of at least, say, a few hundreds. 

Therefore, to solve (82) we resort to a recursive acceptance selection heuristic as in Meucci (2005), which only requires MN calculations and thus converges in a matter of seconds. Intuitively, this routine adds one at a time the best "team player" from all the trades available in the market. More precisely, the routine proceeds as follows 

## A.7.1 The efficient recursive acceptance heuristics 

Step 0. Initialize M ≡ M , the lowest possible number of trades, typically M = 2 in the presence of the budget constraint. Then set the current optimal choice 

**==> picture [215 x 14] intentionally omitted <==**

as the indices of the M securities which give rise to the highest absolute sensitivity to the trade-off target in (19), namely 

**==> picture [233 x 26] intentionally omitted <==**

Refer to Appendix A.7.2 for the computation of the derivative on the right hand side of (85). 

Step 1. Consider all the augmented choices {n1, . . . , nM , qj} obtained by adding the generic j-th element qj from the N −M that populate the complement of the current choice. 

Step 2. Evaluate for all j = 1, . . . , N − M the goodness (81) of the above augmented choices 

**==> picture [230 x 14] intentionally omitted <==**

Step 3. Determine the most effective new candidate, as the one which gives rise to the best augmented choice 

**==> picture [228 x 23] intentionally omitted <==**

22 

Electronic copy available at: https://ssrn.com/abstract=1358533 

Step 4. Add the best element to the current choice 

**==> picture [214 x 19] intentionally omitted <==**

Step 5. Set M ≡ M +1, i.e. set the current choice I[e] M as (88); if the goodness G IeM is satisfactory stop, otherwise go to Step 1. ³ ´ 

## A.7.2 Entropy sensitivities 

**==> picture [215 x 64] intentionally omitted <==**

and recall from (3) and (7) that 

where ◦ denotes the Hadamard product: 

**==> picture [246 x 12] intentionally omitted <==**

Then 

**==> picture [330 x 140] intentionally omitted <==**

and thus 

Using the chain rule and (93) we then obtain 

**==> picture [339 x 81] intentionally omitted <==**

23 

Electronic copy available at: https://ssrn.com/abstract=1358533 

