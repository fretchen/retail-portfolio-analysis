## **Accepted Manuscript** 

Spectrum estimation: A unified framework for covariance matrix estimation and PCA in large dimensions 

## Olivier Ledoit, Michael Wolf 

PII: S0047-259X(15)00094-9 DOI: http://dx.doi.org/10.1016/j.jmva.2015.04.006 Reference: YJMVA 3921 To appear in: _Journal of Multivariate Analysis_ 

**==> picture [80 x 109] intentionally omitted <==**

Received date: 22 November 2013 

Please cite this article as: O. Ledoit, M. Wolf, Spectrum estimation: A unified framework for covariance matrix estimation and PCA in large dimensions, _Journal of Multivariate Analysis_ (2015), http://dx.doi.org/10.1016/j.jmva.2015.04.006 

This is a PDF file of an unedited manuscript that has been accepted for publication. As a service to our customers we are providing this early version of the manuscript. The manuscript will undergo copyediting, typesetting, and review of the resulting proof before it is published in its final form. Please note that during the production process errors may be discovered which could affect the content, and all legal disclaimers that apply to the journal pertain. 

**Click here to download Manuscript: spectrum.pdf** 

**Click here to view linked References** 

Spectrum Estimation: A Unified Framework for Covariance Matrix Estimation and PCA in Large Dimensions 

Olivier Ledoit Michael Wolf _[∗]_ Department of Economics Department of Economics University of Zurich University of Zurich CH-8032 Zurich, Switzerland CH-8032 Zurich, Switzerland olivier.ledoit@econ.uzh.ch michael.wolf@econ.uzh.ch 

November 2014 

## **Abstract** 

Covariance matrix estimation and principal component analysis (PCA) are two cornerstones of multivariate analysis. Classic textbook solutions perform poorly when the dimension of the data is of a magnitude similar to the sample size, or even larger. In such settings, there is a common remedy for both statistical problems: _nonlinear shrinkage_ of the eigenvalues of the sample covariance matrix. The optimal nonlinear shrinkage formula depends on unknown population quantities and is thus not available. It is, however, possible to consistently estimate an oracle nonlinear shrinkage, which is motivated on asymptotic grounds. A key tool to this end is consistent estimation of the set of eigenvalues of the population covariance matrix (also known as the _spectrum_ ), an interesting and challenging problem in its own right. Extensive Monte Carlo simulations demonstrate that our methods have desirable finite-sample properties and outperform previous proposals. 

KEY WORDS: Large-dimensional asymptotics, covariance matrix eigenvalues, nonlinear shrinkage, principal component analysis. 

**==> picture [38 x 44] intentionally omitted <==**

> _∗_ Corresponding author. 

1 

## **1 Introduction** 

This paper tackles three important problems in multivariate statistics: 1) the estimation of the eigenvalues of the covariance matrix; 2) the estimation of the covariance matrix itself; and 3) principal component analysis (PCA). In many modern applications, the matrix dimension is not negligible with respect to the sample size, so textbook solutions based on classic (fixed-dimension) asymptotics are no longer appropriate. A better-suited framework is _large-dimensional asymptotics_ , where the matrix dimension and the sample size go to infinity together, while their ratio — called the _concentration_ — converges to a finite, nonzero limit. Under large-dimensional asymptotics, the sample covariance matrix is no longer consistent, and neither are its eigenvalues nor its eigenvectors. 

One of the interesting features of large-dimensional asymptotics is that principal component analysis can no longer be conducted using covariance matrix eigenvalues. The variation explained by a principal component is not equal to the corresponding sample eigenvalue and — perhaps more surprisingly — it is not equal to the corresponding population eigenvalue either. To the best of our knowledge, this fact has not been noticed before. The variation explained by a principal component is obtained instead by applying a _nonlinear shrinkage_ formula to the corresponding sample eigenvalue. This nonlinear shrinkage formula depends on the unobservable population covariance matrix, but thankfully it can approximated by an _oracle shrinkage_ formula which depends ‘only’ on the unobservable eigenvalues of the population covariance matrix. This is the connection with the first of the three problems mentioned above. Once we have a consistent estimator of the population eigenvalues, we can use it to derive a consistent estimator of the oracle shrinkage. 

The connection with the second problem, the estimation of the whole covariance matrix, is that the nonlinear shrinkage formula that gives the variation explained by a principal component also yields the optimal rotation-equivariant estimator of the covariance matrix according to the Frobenius norm. Thus, if we can consistently estimate the population eigenvalues, and if we plug them into the oracle shrinkage formula, we can address the problems of PCA and covariance matrix estimation in a unified framework. 

It needs to be pointed out here that in a rotation-equivariant framework, consistent (or even improved) estimators of the population eigenvectors are not available; instead, one needs to retain the sample eigenvectors. As a consequence, consistent estimation of the population covariance matrix itself is not possible. Nevertheless, a rotation-equivariant estimator can still be very useful for practical applications, as evidenced by the popularity of the previous proposal of Ledoit and Wolf (2004). An alternative approach, which allows for consistent estimation of the population covariance matrix under suitable regularity conditions, is to impose additional structure on the estimation problem, such as sparseness, a graph model, or an (approximate) factor model. But whether such structure does indeed exist is something that cannot be verified from the data. Therefore, at least in some applications, a structure-free approach will be preferred by applied researchers. This is the problem that we address, aiming to further improve upon Ledoit and Wolf (2004). 

2 

Of course estimating population eigenvalues consistently under large-dimensional asymptotics is no trivial matter. Until recently, most researchers in the field even feared it might be impossible because deducing population eigenvalues from sample eigenvalues showed some symptoms of _ill-posedness_ . This means that small estimation errors in the sample eigenvalues would be amplified by the specific mathematical structure of the asymptotic relationship between sample and population eigenvalues. But two recent articles by Mestre (2008) and El Karoui (2008) challenged this widely-held belief and gave some hope that it might be possible after all to estimate the population eigenvalues consistently. Still, a general satisfactory solution is not available to date. 

The work of Mestre (2008) only applies when the number of distinct population eigenvalues remains finite as matrix dimension goes to infinity. In practice, this means that the number of distinct eigenvalues must be negligible with respect to the total number of eigenvalues. As a further restriction, the number of distinct eigenvalues and their multiplicities must be known. The only unknown quantities to be estimated are the locations of the eigenvalues; of course, this is still a difficult task. Yao et al. (2012) propose a more general estimation procedure that does not require knowledge of the multiplicities, though it still requires knowledge of the number of distinct population eigenvalues. This setting is too restrictive for many applications. 

The method developed by El Karoui (2008) allows for an arbitrary set of population eigenvalues, but does not appear to have good finite-sample properties. In fact, our simulations seem to indicate that this estimator is not even consistent; see Section 5.1.1. 

The contribution of the present paper is, therefore, to develop an estimator of the population eigenvalues that is consistent under large-dimensional asymptotics _regardless_ of whether or not they are clustered, and that also performs well in finite sample. This is achieved through a more precise characterization of the asymptotic behavior of sample eigenvalues. Whereas existing results only specify how the eigenvalues behave on average, namely, how many fall in any given interval, we determine _individual_ limits. 

Our second contribution is to show how this consistent estimator of population eigenvalues can be used for improved estimation of the covariance matrix when the dimension is large compared to the sample size. This was already considered in Ledoit and Wolf (2012), but only in the limited setup where the dimension is smaller than the sample size. Thanks to the advances introduced in the present paper, we can also handle the more difficult case where the dimension exceeds the sample size and the sample covariance matrix is singular. 

Our third and contribution is to show how the same nonlinear shrinkage formula can be used to estimate the fraction of variation explained by a given collection of principal components in PCA, which is key in deciding how many principal components to retain. 

The remainder of the paper is organized as follows. Section 2 presents our estimator of the eigenvalues of the population covariance matrix under large-dimensional asymptotics. Section 3 discusses covariance matrix estimation, and Section 4 principal component analysis. Section 5 studies finite-sample performance via Monte Carlo simulations. Section 6 provides a brief empirical application of PCA to stock return data. Section 7 concludes. The proofs of all mathematical results are collected in the appendix. 

3 

## **2 Estimation of Population Covariance Matrix Eigenvalues** 

## **2.1 Large-Dimensional Asymptotics and Basic Framework** 

Let _n_ denote the sample size and _p_[..] = _p_ ( _n_ ) the number of variables. Throughout the paper, it is assumed that the ratio _p/n_ converges as _n →∞_ to a limit _c ∈_ (0 _,_ 1) _∪_ (1 _, ∞_ ), called the _concentration_ . The case _c_ = 1 is ruled out for technical reasons. We make the following assumptions. 

- (A1) The population covariance matrix Σ _n_ is a nonrandom _p_ -dimensional positive definite matrix. 

- (A2) _Xn_ is an _n × p_ matrix of real independent and identically distributed (i.i.d.) random variables with zero mean, unit variance, and finite fourth moment. One only observes _Yn_[..] = _Xn_ Σ[1] _n[/]_[2][,][so][neither] _[X] n_[nor][Σ] _n_[are][observed][on][their][own.] 

- (A3) _**τ** n_[..] = ( _τn,_ 1 _, . . . , τn,p_ ) _[′]_ denotes a system of eigenvalues of Σ _n_ , sorted in increasing order, and ( _vn,_ 1 _, . . . , vn,p_ ) denotes an associated system of eigenvectors. The empirical distribution function (e.d.f.) of the population eigenvalues is defined as: _∀t ∈_ R _, Hn_ ( _t_ )[..] = _p[−]_[1][ �] _[p] i_ =1 1 [ _τn,i,_ + _∞_ )( _t_ ), where 1 denotes the indicator function of a set. _Hn_ is called the _spectral distribution (function)_ . It is assumed that _Hn_ converges weakly to a limit law _H_ , called the _limiting spectral distribution (function)_ . 

- (A4) Supp( _H_ ), the support of _H_ , is the union of a finite number of closed intervals, bounded away from zero and infinity. Furthermore, there exists a compact interval in (0 _, ∞_ ) that contains Supp( _Hn_ ) for all _n_ large enough. 

Let _**λ** n_[..] = ( _λn,_ 1 _, . . . , λn,p_ ) _[′]_ denote a system of eigenvalues of the sample covariance matrix _Sn_[..] = _n[−]_[1] _Yn[′][Y][n]_[=] _[n][−]_[1][Σ][1] _n[/]_[2] _[X] n[′][X] n_[Σ] _n_[1] _[/]_[2][,][sorted][in][increasing][order,][and][let][(] _[u] n,_ 1 _[, . . . , u] n,p_[)] denote an associated system of eigenvectors. The first subscript, _n_ , may be omitted when no confusion is possible. The e.d.f. of the sample eigenvalues is defined as: _∀t ∈_ R _, Fn_ ( _t_ )[..] = _p[−]_[1][ �] _[p] i_ =1 1 [ _λi,_ + _∞_ )( _t_ ). The literature on the eigenvalues of sample covariance matrices under large-dimensional asymptotics — also known as _random matrix theory_ (RMT) literature — is based on a foundational result due to Marˇcenko and Pastur (1967). It has been strengthened and broadened by subsequent authors including Silverstein (1995), Silverstein and Bai (1995), Silverstein and Choi (1995), and Bai and Silverstein (1998, 1999), among others. These articles imply that there exists a limiting sample spectral distribution _F_ such that 

**==> picture [298 x 13] intentionally omitted <==**

In other words, the _average_ number of sample eigenvalues falling in any given interval is known asymptotically. 

In addition, the existing literature has unearthed important information about the limiting distribution _F_ . Silverstein and Choi (1995) show that _F_ is everywhere continuous except 

4 

(potentially) at zero, and that the mass that _F_ places at zero is given by 

**==> picture [284 x 23] intentionally omitted <==**

Furthermore, there is a seminal equation relating _F_ to _H_ and _c_ . Some additional notation is required to present this equation. 

For any nondecreasing function _G_ on the real line, _mG_ denotes the _Stieltjes transform_ of _G_ : 

**==> picture [38 x 44] intentionally omitted <==**

**==> picture [183 x 25] intentionally omitted <==**

where C[+] denotes the half-plane of complex numbers with strictly positive imaginary part. 

The Stieltjes transform admits a well-known inversion formula: 

**==> picture [324 x 28] intentionally omitted <==**

if _G_ is continuous at _a_ and _b_ . Here, and in the remainder of the paper, we shall use the notations Re( _z_ ) and Im( _z_ ) for the real and imaginary parts, respectively, of a complex number _z_ , so that 

**==> picture [155 x 11] intentionally omitted <==**

The most elegant version of the equation relating _F_ to _H_ and _c_ , due to Silverstein (1995), states that _m_[..] = _mF_ ( _z_ ) is the unique solution in the set 

**==> picture [289 x 26] intentionally omitted <==**

to the equation 

**==> picture [353 x 27] intentionally omitted <==**

As explained, the Stieltjes transform of _F_ , _mF_ , is a function whose domain is the upper half of the complex plane. It can be extended to the real line, since Silverstein and Choi (1995) ˘ ˘ show that: _∀λ ∈_ R _\ {_ 0 _},_ lim _z∈_ C+ _→λ mF_ ( _z_ ) =[..] _mF_ ( _λ_ ) exists. When _c <_ 1, _mF_ (0) also exists and _F_ has a continuous derivative _F[′]_ = _π[−]_[1] Im [ ˘ _mF_ ] on all of R with _F[′] ≡_ 0 on ( _−∞,_ 0]. (One should remember that although the argument of _m_ ˘ _F_ is real-valued now, the output of the function is still a complex number.) 

For purposes that will become apparent later, it is useful to reformulate equation (2.5). The limiting e.d.f. of the eigenvalues of _n[−]_[1] _Yn[′][Y][n]_[=] _[n][−]_[1][Σ] _n_[1] _[/]_[2] _[X] n[′][X][n]_[Σ] _n_[1] _[/]_[2] was defined as _F_ . In addition, define the limiting e.d.f. of the eigenvalues of _n[−]_[1] _YnYn[′]_[=] _[n][−]_[1] _[X][n]_[Σ] _[n][X] n[′]_[as] _[F]_ ; note that the eigenvalues of _n[−]_[1] _Yn[′][Y][n]_[and] _[n][−]_[1] _[Y][n][Y] n[′]_[only][differ][by] _[|][n][ −][p][|]_[zero][eigenvalues.][It][then] holds: 

**==> picture [315 x 13] intentionally omitted <==**

**==> picture [315 x 23] intentionally omitted <==**

**==> picture [46 x 39] intentionally omitted <==**

**==> picture [328 x 48] intentionally omitted <==**

5 

(Recall here that _F_ has mass ( _c−_ 1) _/c_ at zero when _c >_ 1, so that both _F_ and _F_ are nonnegative functions indeed for any value _c >_ 0.) 

With this notation, equation (1.13) of Marˇcenko and Pastur (1967) reframes equation (2.5) as: for each _z ∈_ C[+] , _m_[..] = _mF_ ( _z_ ) is the unique solution in C[+] to the equation 

**==> picture [301 x 29] intentionally omitted <==**

While in the case _c <_ 1, _m_ ˘ _F_ (0) exists and _F_ is continuously differentiable on all of R, as mentioned above, in the case _c >_ 1, _m_ ˘ _F_ (0) exists and _F_ is continuously differentiable on all of R. 

## **2.2 Individual Behavior of Sample Eigenvalues: the QuEST Function** 

We introduce a nonrandom multivariate function called the _Quantized Eigenvalues Sampling Transform_ , or QuEST for short, which discretizes, or _quantizes_ , the relationship between _F_ , _H_ , and _c_ defined in equations (2.1)–(2.3). For any positive integers _n_ and _p_ , the QuEST function, denoted by _Qn,p_ , is defined as 

**==> picture [343 x 32] intentionally omitted <==**

where _∀z ∈_ C[+] _m_[..] = _m_ **[t]**[is][the][unique][solution][in][the][set] _n,p_[(] _[z]_[)] 

**==> picture [425 x 213] intentionally omitted <==**

to the equation 

It is obvious that equation (2.13) quantizes equation (2.4), that equation (2.14) quantizes equation (2.5), and that equation (2.15) quantizes equations (2.2) and (2.3). Thus, _Fn,p_ **[t]**[is][the] limiting distribution (function) of sample eigenvalues corresponding to the population spectral _−_ 1 distribution (function) _p[−]_[1][ �] _[p] i_ =1 1 [ _ti,_ + _∞_ ). Furthermore, by equation (2.16), � _Fn,p_ **[t]** � represents the inverse spectral distribution function, also known as the _quantile_ function. 

6 

**Remark 2.1** (Definition of Quantiles) **.** The standard definition of the ( _i −_ 0 _._ 5) _/p_ quantile _−_ 1 _−_ 1 of _Fn,p_ **[t]**[is] � _Fn,p_ **[t]** � (( _i −_ 0 _._ 5) _/p_ ), where � _Fn,p_ **[t]** � is defined in equation (2.16). It turns out, however, that the ‘smoothed’ version _qn,p[i]_[(] **[t]**[)][given][in][equation][(2.17)][leads][to][improved][ac-] curacy, higher stability, and faster computations of our numerical algorithm, to be detailed below, in practice. 

Since _Fn_ is an empirical distribution (function), its quantiles are not uniquely defined. For example, the statistical software R offers nine different versions of sample quantiles in its function `quantile` ; version 5 corresponds to our convention of considering _λn,i_ as the ( _i−_ 0 _._ 5) _/p_ quantile of _Fn_ . 

Consequently, a set of ( _i −_ 0 _._ 5) _/p_ quantiles ( _i_ = 1 _, . . . , p_ ) is given by _Qn,p_ ( **t** ) for _Fn,p_ **[t]**[and] is given by _**λ** n_ for _Fn_ . The relationship between _Qn,p_ ( **t** ) and _**λ** n_ is further elucidated by the following theorem. 

**Theorem 2.1.** _If Assumptions (A1)–(A4) are satisfied, then_ 

**==> picture [290 x 31] intentionally omitted <==**

Theorem 2.1 states that the sample eigenvalues converge individually to their nonrandom QuEST function counterparts (as determined by the set of population eigenvalues _**τ** n_ ). This individual notion of convergence is defined as the Euclidian distance between the vectors _**λ** n_ and _Qn,p_ ( _**τ** n_ ), normalized by the matrix dimension _p_ . It is the appropriate normalization because, as _p_ goes to infinity, the left-hand side of equation (2.18) approximates the _L_[2] distance between _−_ 1 the functions _Fn[−]_[1] and � _Fn,p_[τ] _[ n]_ � . This metric can be thought of as a ‘cross-sectional’ mean squared error, in the same way that _Fn_ is a cross-sectional distribution function. 

Theorem 2.1 improves over the well-known results from the random matrix theory literature reviewed in Section 2.1 in two significant ways. 

- 1) It is based on the _p_ population eigenvalues _**τ** n_ , not the limiting spectral distribution _H_ . Dealing with _**τ** n_ (or, equivalently, _Hn_ ) is straightforward because it is integral to the actual data-generating process; whereas dealing with _H_ is more delicate because we do not know how _Hn_ converges to _H_ . Also there are potentially different _H_ ’s that _Hn_ could converge to, depending on what we assume will happen as the dimension increases. 

- 2) Theorem 2.1 characterizes the _individual_ behavior of the sample eigenvalues, whereas equation (2.1) only characterizes their _average_ behavior, namely, what proportion falls in any given interval. Individual results are more precise than average results. Thus, Theorem 2.1 shows that the sample eigenvalues are better behaved under large-dimensional asymptotics than previously thought. 

Both of these improvements are made possible thanks to the introduction of the QuEST function. In spite of the apparent complexity of the mathematical definition of the QuEST function, it can be computed quickly and efficiently along with its analytical Jacobian as evidenced by Figure 2.1, and it behaves well numerically. 

7 

**==> picture [299 x 167] intentionally omitted <==**

**----- Start of picture text -----**<br>
Average Computation Time<br>1.5<br>QuEST Function<br>Analytical Jacobian<br>1<br>0.5<br>0<br>0 200 400 600 800 1000<br>Matrix Dimension   p<br>Seconds<br>**----- End of picture text -----**<br>


Figure 2.1: Average computation time for the QuEST function and its analytical Jacobian. The setup is the same as in Figure 5.1 below. The QuEST function and its analytical Jacobian are programmed in Matlab. The computer is a 2 _._ 4 GHz Quad-Core Intel Xeon desktop Mac. 

## **2.3 Consistent Estimation of Population Eigenvalues** 

Once the truth of Theorem 2.1 has been established, it becomes tempting to construct an estimator of population covariance matrix eigenvalues simply by minimizing the expression on the left-hand side of equation (2.18) over all possible sets of population eigenvectors. This is exactly what we do in the following theorem. 

**Theorem 2.2.** _Suppose that Assumptions (A1)–(A4) are satisfied. Define_ 

**==> picture [304 x 31] intentionally omitted <==**

_where_ _**λ** n[..]_ = ( _λn,_ 1 _, . . . , λn,p_ ) _[′] are the sample covariance matrix eigenvalues, and Qn,p_ ( **t** ) _[..]_ = _′_ � _qn,p_[1][(] **[t]**[)] _[, . . . , q] n,p[p]_[(] **[t]**[)] � _is the nonrandom QuEST function defined in equations_ (2.11) _–_ (2.14) _;_ � � � _both_ _**τ** n and_ _**λ** n are assumed sorted in increasing order. Let τn,i denote the ith entry of_ _**τ** n_ ( _i_ = 1 _, . . . , p_ ) _, and let_ _**τ** n[..]_ = ( _τn,_ 1 _, . . . , τn,p_ ) _[′] denote the population covariance matrix eigenvalues sorted in increasing order. Then_ 

**==> picture [38 x 44] intentionally omitted <==**

**==> picture [277 x 31] intentionally omitted <==**

Theorem 2.2 shows that the estimated eigenvalues converge _individually_ to the population eigenvalues, in the same sense as above, using the dimension-normalized Euclidian distance. 

**Remark 2.2.** Mathematically speaking, equation (2.19) performs two tasks: it projects _**λ** n_ onto the image of the QuEST function, and then inverts the QuEST function. Since the image of the QuEST function is a strict subset of [0 _, ∞_ ) _[p]_ , _**λ** n_ will generally be outside of it. It is the first of these two tasks that gets around any potential ill-posedness by _regularizing_ the set of observed sample eigenvalues. 

8 

Practically speaking, both tasks are performed simultaneously by a nonlinear optimizer. We TM use a standard off-the-shelf commercial software called SNOPT (Version 7.4), see Gill et al. (2002), but other choices may work well too. 

## **2.4 Further Details on the Minimization Algorithm** 

At first sight, performing the minimization in equation (2.19) may seem non-trivial when the dimension _p_ is large. Our optimizer of choice SNOPT handles it by resorting to a technique known as _Sequential Quadratic Programming_ (SQP). Define the objective function to be minimized as 

**==> picture [230 x 31] intentionally omitted <==**

Let **t**[(] _[k]_[)] denote the point attained after the _k_ th iteration of the optimizer. SNOPT uses a second-order Taylor expansion of the function Ψ[λ] _n,p[n]_[around][the][point] **[t]**[(] _[k]_[)][:] 

**==> picture [412 x 23] intentionally omitted <==**

where _∇_ Ψ[λ] _n,p[n]_[denotes the gradient vector and] _[ ∇]_[2][Ψ][λ] _n,p[n]_[denotes the Hessian matrix.][With this ap-] proximation, minimizing the objective function Ψ[λ] _n,p[n]_[reduces to a quadratic programming prob-] lem which SNOPT solves quickly and efficiently using a dedicated sub-solver called SQOPT. The resulting solution becomes the pivotal point for the next iteration **t**[(] _[k]_[+1)] . Thus, a potentially challenging nonlinear optimization problem is replaced by a sequence of more easily manageable quadratic optimization problems. 

There are two salient features that make SNOPT stand out from the competition. First, it estimates the Hessian internally using the BFGS quasi-Newton update, therefore the user does not have to supply a function computing the Hessian. (In practice, we only have to supply the QuEST function together with its gradient and tell SNOPT to solve the problem for us, without concerning ourselves with what happens “under the hood”.) Second, SNOPT is specifically designed for problems with many thousands of constraints and variables; consequently, it can handle large-dimensional covariance matrices without difficulty. 

## **2.5 Comparison with Other Approaches** 

El Karoui (2008) also attempts to discretize equation (2.5) and invert it, but he opts for a completely opposite method of discretization that does not exploit the natural discreteness of the population spectral distribution for finite _p_ . If the population spectral distribution _Hn_ is approximated by a convex linear combination of step functions 

**==> picture [412 x 31] intentionally omitted <==**

then in the optimization problem (2.19), we keep the weights _wi_ ( _i_ = 1 _, . . . , p_ ) fixed at 1 _/p_ while varying the location parameters _ti_ ( _i_ = 1 _, . . . , p_ ). In contrast, El Karoui (2008) does exactly 

9 

the reverse: he keeps the location parameters _ti_ on a grid while varying the weights _wi_ . Thus, El Karoui (2008) projects the population spectral distribution onto a “dictionary”. Furthermore, instead of matching population eigenvalues to sample eigenvalues on R, he matches a function of _mH_ �[to][a][function][of] _[m][F][n]_[on][C][+][,][which][makes][his][algorithm][relatively][compli-] cated; see Ledoit and Wolf (2012, pages 1043–1044). Despite our best efforts, we were unable to replicate his convergence results in Monte Carlo simulations: in our implementation[1] , his estimator performs poorly overall and does not even appear to be consistent; see Section 5.1.1. Unless someone circulates an implementation of the algorithm described in El Karoui (2008) that works, we have to write off this approach as impractical. 

Another related paper is the one by Ledoit and Wolf (2012). They use the same discretization strategy as El Karoui (2008) (fix location parameters and vary weights) but, as we do here, match population eigenvalues to sample eigenvalues on the real line. Unlike we do here, they measure closeness by a sup-distance rather than by the Euclidean distance. Ledoit and Wolf (2012) only consider the case _p < n_ . Unfortunately, their nonlinear optimizer no longer converges reliably in the case _p > n_ , as we found out in subsequent experiments; this necessitated the development of the alternative discretization strategy described above, as well as the change from sup-distance to Euclidean distance to measure closeness. 

Furthermore, Ledoit and Wolf (2012) are not directly interested in estimating the population eigenvalues; it is just an intermediary step towards their ultimate objective, which is the estimation of the covariance matrix itself. Therefore they do not report any Monte Carlo simulations on the finite-sample behavior of their estimator of the population eigenvalues. 

In any case, the aim of the present paper is to develop an estimator of the population eigenvalues that works also when _p > n_ , so the approach of Ledoit and Wolf (2012) is ruled out. The different discretization strategy that we employ here, together with the alternative distance measure, enables us to construct an estimator of _**τ** n_ that works across both cases _p < n_ and _p > n_ . It is important to point out that the new estimator of population eigenvalues is not only more general, in the sense that it also works for the case _p > n_ , but it also works better for the case _p < n_ ; see Section 5.2. 

As for the papers of Mestre (2008) and Yao et al. (2012), their methods are based on contour integration of analytic functions in the complex plane. They can only extract a finite number _M_[¯] of functionals of _Hn_ , such as the locations of high-multiplicity eigenvalue clusters, or the trace of powers of Σ _n_ . The main difference with our method is that we extract many more items of information: namely, _p_ population eigenvalues. This distinction is crucial because the ratio _M/p_[¯] vanishes asymptotically. It explains why we are able to recover the whole population spectrum in the general case, whereas they are not. 

> 1We implemented this estimator to the best of our abilities, following the description in El Karoui (2008). Despite several attempts, we were not able to obtain the original code. 

**==> picture [46 x 39] intentionally omitted <==**

10 

## **3 Covariance Matrix Estimation** 

The estimation of the covariance matrix Σ _n_ is already considered by Ledoit and Wolf (2012), but only for the case _p < n_ . In particular, they propose a nonlinear shrinkage approach, which we will now extend to the case _p > n_ . To save space, the reader is referred to their paper for a more detailed discussion of the nonlinear shrinkage methodology and a comparison to other estimation strategies of large-dimensional covariance matrices, such as the linear shrinkage estimator of Ledoit and Wolf (2004). 

## **3.1 Oracle Shrinkage** 

The starting point is to restrict attention to _rotation-equivariant_ estimators of Σ _n_ . To be more specific, let _W_ be an arbitrary _p_ -dimensional rotation matrix. Let Σ[�] _n_[..] = Σ[�] _n_ ( _Yn_ ) be an estimator of Σ _n_ . Then the estimator is said to be _rotation-equivariant_ if it satisfies Σ[�] _n_ ( _YnW_ ) = _W[′]_ Σ[�] _n_ ( _Yn_ ) _W_ . In other words, the estimate based on the rotated data equals the rotation of the estimate based on the original data. In the absence of any _a priori_ knowledge about the structure of Σ _n_ , such as sparseness or a factor model, it is natural to consider only estimators of Σ _n_ that are rotation-equivariant. 

The class of rotation-equivariant estimators of the covariance that are a function of the sample covariance matrix is constituted of all the estimators that have the same eigenvectors as the sample covariance matrix; for example, see Perlman (2007, Section 5.4). Every such rotation-equivariant estimator is thus of the form 

**==> picture [344 x 13] intentionally omitted <==**

and where _Un_ is the matrix whose _i_ th column is the sample eigenvector _ui_[..] = _un,i_ . This is the class of rotation-equivariant estimators already studied by Stein (1975, 1986). 

We can rewrite the expression for such a rotation-equivariant estimator as 

**==> picture [275 x 31] intentionally omitted <==**

This alternative expression shows that any such rotation-equivariant estimator is a linear combination of _p_ rank-1 matrices _uiu[′] i_[(] _[i]_[ = 1] _[, . . . , p]_[).][But since the] _[ {][u][i][}]_[ form an orthonormal basis] in R _[p]_ , the resulting estimator is still of full rank _p_ , provided that all the weights _di_ ( _i_ = 1 _, . . . , p_ ) are strictly positive. 

**Remark 3.1** (Rotation-equivariant Estimators versus Structured Estimators) **.** By construction, the class (3.1) of rotation-invariant estimators have the same eigenvectors as the sample covariance matrix. In particular, consistent estimation of the covariance matrix is not possible under large-dimensional asymptotics. 

Another approach would be to impose additional structure on the estimation problem, such as sparseness (Bickel and Levina, 2008), a graph model (Rajaratnam et al., 2008), or 

11 

an (approximate) factor model (Fan et al., 2008).[2] The advantage of doing so is that, under suitable regularity conditions, consistent estimation of the covariance matrix is possible. The disadvantage is that if the assumed structure is misspecified, the estimator of the covariance matrix can be arbitrarily bad; and whether the structure is correctly specified can never be verified from the data alone. 

Rotation-equivariant estimators are widely and successfully used in practice in situations where knowledge on additional structure is not available (or doubtful). This is evidenced by the many citations to Ledoit and Wolf (2004) who propose a linear shrinkage estimator that also belongs to the class (3.1); for example, see the beginning of Section 5.2. Therefore, developing a new, nonlinear shrinkage estimator that outperforms this previous proposal will be of substantial interest to applied researchers. 

The first objective is to find the matrix in the class (3.1) of rotation-equivariant estimators that is closest to Σ _n_ . To measure distance, we choose the Frobenius norm defined as 

**==> picture [365 x 16] intentionally omitted <==**

(Dividing by the dimension of the square matrix _AA[′]_ inside the root is not standard, but we do this for asymptotic purposes so that the Frobenius norm remains constant equal to one for the identity matrix regardless of the dimension; see Ledoit and Wolf (2004).) As a result, we end up with the following minimization problem: 

**==> picture [112 x 17] intentionally omitted <==**

Elementary matrix algebra shows that its solution is 

**==> picture [364 x 14] intentionally omitted <==**

Let _y ∈_ R _[p]_ be a random vector with covariance matrix Σ _n_ , drawn independently from the sample covariance matrix _Sn_ . We can think of _y_ as an out-of-sample observation. Then _d[∗] i_[is][recognized][as][the][variance][of][the][linear][combination] _[u][′] i[y]_[,][conditional][on] _[S][n]_[.][In][view][of] the expression (3.2), it makes intuitive sense that the matrices _uiu[′] i_[whose][associated][linear] combination _u[′] i[y]_[have higher out-of-sample variance should receive higher weight in computing] the estimator of Σ _n_ . 

The optimal estimator is thus given by 

**==> picture [336 x 14] intentionally omitted <==**

(Clearly _Sn[∗]_[is][not][a] _[feasible]_[estimator,][as][it][is][based][on][the][population][covariance][matrix][Σ] _[n]_[.)] 

By generalizing the Marˇcenko-Pastur equation (2.5), Ledoit and P´ech´e (2011) show that _d[∗] i_ can be approximated by the asymptotic quantities 

**==> picture [404 x 58] intentionally omitted <==**

> 2We only list one representative reference for each field here to save space. 

12 

from which they deduce their oracle estimator 

**==> picture [340 x 14] intentionally omitted <==**

The key between _Dn[∗]_[and] _[D] n[or]_[is][that][the][former][depends][on][the][unobservable] population covariance matrix, whereas the latter depends on the limiting distribution of sample eigenvalues, _F_ , which makes it amenable to consistent estimation. It turns out that this estimation problem is solved if a consistent estimator of the population eigenvalues _**τ** n_ is available. 

## **3.2 Nonlinear Shrinkage Estimator** 

## **3.2.1 The Case** _p < n_ 

**==> picture [52 x 46] intentionally omitted <==**

We start with the case _p < n_ , which was already considered by Ledoit and Wolf (2012). Silverstein and Choi (1995) show how the support of _F_ , denoted by Supp( _F_ ), is determined; also see Section 2.3 of Ledoit and Wolf (2012). Supp( _F_ ) is seen to be the union of a finite number of disjoint compact intervals, bounded away from zero. To simplify the discussion, we will assume from here on that Supp( _F_ ) is a single compact interval, bounded away from zero, with _F[′] >_ 0 in the interior of this interval. But if Supp( _F_ ) is the union of a finite number of such intervals, the arguments presented in this section as well as in the remainder of the paper apply separately to each interval. In particular, our consistency results presented below can be easily extended to this more general case. 

Recall that, for any **t**[..] = ( _t_ 1 _, . . . , tp_ ) _[′] ∈_ [0 _,_ + _∞_ ) _[p]_ , equations (2.13)–(2.14) define _m_ **[t]** _n,p_[as][the] Stieltjes transform of _Fn,p_ **[t]**[, the limiting distribution of sample eigenvalues corresponding to the] population spectral distribution _p[−]_[1][ �] _[p] i_ =1 1 [ _ti,_ + _∞_ ). Its domain is the strict upper half of the complex plane, but it can be extended to the real line since Silverstein and Choi (1995) prove that _∀λ ∈_ R _−{_ 0 _}_ lim _z∈_ C+ _→λ m_ **[t]** _n,p_[(] _[z]_[) =][..] _[m]_[˘] **[t]** _n,p_[(] _[λ]_[)][exists.] 

Ledoit and Wolf (2012) show how a consistent estimator of _m_ ˘ _F_ can be derived from a consistent estimator of _**τ** n_ , such as � _**τ** n_ defined in Theorem 2.2. Their Proposition 4.3 establishes that _m_ ˘[τ] _n,p_[�] _[ n]_[(] _[λ]_[)] _[ →][m]_[˘] _[F]_[(] _[λ]_[) uniformly in] _[ λ][ ∈]_[Supp][(] _[F]_[), except for two arbitrarily small regions at the] lower and upper end of Supp( _F_ ). Replacing _m_ ˘ _F_ with _m_ ˘[τ] _n,p_[�] _[ n]_[and] _[ c]_[ with] _[ p/n]_[ in Ledoit][and][P´ech´e] (2011)’s oracle quantities _d[or] i_ of (3.6) yields 

**==> picture [336 x 36] intentionally omitted <==**

(Note here that in the case _p < n_ , all sample eigenvalues _λi_ are positive almost surely, for _n_ large enough, by the results of Bai and Silverstein (1998).) In turn, the _bona fide_ nonlinear shrinkage estimator of Σ _n_ is obtained as: 

**==> picture [46 x 39] intentionally omitted <==**

**==> picture [332 x 15] intentionally omitted <==**

13 

## **3.2.2 The Case** _p > n_ 

We move on to the case _p > n_ , which was not considered by Ledoit and Wolf (2012). In this case, _F_ is a mixture distribution with a discrete part and a continuous part. The discrete part is a point mass at zero with mass ( _c −_ 1) _/c_ . The continuous part has total mass 1 _/c_ and its support is the union of a finite number of disjoint intervals, bounded away from zero; again, see Silverstein and Choi (1995). 

It can be seen from equations (2.6)–(2.9) that _F_ corresponds to the continuous part of _F_ , scaled to be a proper distribution (function): lim _t→∞ F_ ( _t_ ) = 1. Consequently, Supp( _F_ ) = _{_ 0 _} ∪_ Supp( _F_ ). To simplify the discussion, we will assume from here on that Supp( _F_ ) is a single compact interval, bounded away from zero, with _F ′ >_ 0 in the interior of this interval. But if Supp( _F_ ) is the union of a finite number of such intervals, the arguments presented in this section as well as in the remainder of the paper apply separately to each interval. In particular, our consistency results presented below can be easily extended to this more general case. 

The oracle quantities _d[or] i_ of (3.6) involve _m_ ˘ _F_ (0) and _m_ ˘ _F_ ( _λi_ ) for various _λi >_ 0; recall that _m_ ˘ _F_ (0) exists in the case _c >_ 1. 

Using the original Marˇcenko-Pastur equation (2.10), a strongly consistent estimator of the ˘ ˘ quantity _mF_ (0) is the unique solution _m_ =[..] _m_[�] _F_ (0) in (0 _, ∞_ ) to the equation 

**==> picture [276 x 35] intentionally omitted <==**

where _**τ**_ � _n_[..] = ( _τ_ �1 _, . . . ,_ � _τp_ ) _[′]_ is defined as in Theorem 2.2. 

Again, since _**τ**_ � _n_ is consistent for _**τ** n_ , Proposition 4.3 of Ledoit and Wolf (2012) implies that _m_ ˘[τ] _n,p_[�] _[ n]_[(] _[λ]_[)] _[→][m]_[˘] _[F]_[(] _[λ]_[)][uniformly][in] _[λ][∈]_[Supp][(] _[F]_ ), except for two arbitrarily small regions at the lower and upper end of Supp( _F_ ). 

Finally, the _bona fide_ nonlinear shrinkage estimator of Σ _n_ is obtained as (3.9) but now with 

**==> picture [375 x 64] intentionally omitted <==**

## **3.3 Strong Consistency** 

The following theorem establishes that our nonlinear shrinkage estimator, based on the estimator _**τ**_ � _n_ of Theorem 2.2, is strongly consistent for the oracle estimator across both cases _p < n_ and _p > n_ . 

**Theorem 3.1.** _Let_ _**τ**_ � _n be an estimator of the eigenvalues of the population covariance matrix satisfying p[−]_[1][ �] _[p] i_ =1[[] _[τ]_[�] _[n,i][ −][τ][n,i]_[]][2] _−→_[a] _[.]_[s] _[.]_ 0 _. Define the nonlinear shrinkage estimator S_[�] _n as in_ (3.9) _, where the d_[�] _i are as in_ (3.8) _in the case p < n and as in_ (3.11) _in the case p > n._ a _._ s _. Then ||S_[�] _n − Sn[or][||][F] −→_ 0 _._ 

14 

**Remark 3.2.** We have to rule out the case _c_ = 1 (or _p_ = _n_ ) for mathematical reasons. 

First, we need Supp( _F_ ) to be bounded away from zero to establish various consistency results. But when _c_ = 1, then Supp( _F_ ) can start at zero, that is, there exists _u >_ 0 such that _F[′]_ ( _λ_ ) _>_ 0 for all _λ ∈_ (0 _, u_ ). This was already established by Marˇcenko and Pastur (1967) for the special case when _H_ is a point mass at one. In particular, the resulting (standard) Marˇcenko-Pastur distribution _F_ has density function 

**==> picture [230 x 33] intentionally omitted <==**

and has point mass ( _c −_ 1) _/c_ at the origin if _c >_ 1, where _a_[..] = (1 _−[√] c_ )[2] and _b_[..] = (1 + _[√] y_ )[2] ; for example, see Bai and Silverstein (2010, Section 3.3.1). 

Second, we also need the assumption _c_ = 1 ‘directly’ in the proof of Theorem 3.1 to demonstrate that the summand _D_ 1 in (A.17) converges to zero. 

Although the case _c_ = 1 is not covered by the mathematical treatment, we can still address it in Monte Carlo simulations; see Section 5.2. 

## **4 Principal Component Analysis** 

Principal component analysis (PCA) is one of the oldest and best-known techniques of multivariate analysis, dating back to Pearson (1901) and Hotelling (1933); for a comprehensive treatment, see Jolliffe (2002). 

## **4.1 The Central Idea and the Common Practice** 

The central idea of PCA is to reduce the dimensionality of a data set consisting of a large number of interrelated variables, while retaining as much as possible of the variation present in the data set. This is achieved by transforming the original variables to a new set of _uncorrelated_ variables, the principal components, which are ordered so that the ‘largest’ _few_ retain most of the variation present in _all_ of the original variables. 

More let _y ∈_ R _[p]_ be a random vector with covariance matrix Σ; in this section, it will be convenient to drop the subscript _n_ from the covariance matrix and related quantities. Let (( _τ_ 1 _, . . . , τp_ ); ( _v_ 1 _, . . . , vp_ )) denote a system of eigenvalues and eigenvectors of Σ. To be consistent with our former notation, we assume that the eigenvalues _τi_ are sorted in _increasing_ order. Then the principal components of _y_ are given by _v_ 1 _[′][y, . . . , v] p[′][y]_[.][Since][the][eigenvalues] _[τ][i]_ are sorted in increasing order, the principal component with the largest variance is _vp[′][y]_[and the] principal component with the smallest variance is _v_ 1 _[′][y]_[.][The][eigenvector] _[v][i]_[is][called][the] _[vector] of coefficients_ or _loadings_ for the _i_ th principal component ( _i_ = 1 _, . . . , p_ ). 

Two brief remarks are in order. First, some authors use the term _principal components_ for the eigenvectors _vi_ ; but we agree with Jolliffe (2002, Section 1.1) that this usage is confusing and that it is preferable to reserve the term for the derived variables _vi[′][y]_[.][Second,][in][the][PCA] literature, in contrast to the bulk of the multivariate statistics literature, the eigenvalues _τi_ are 

15 

generally sorted in decreasing order so that _v_ 1 _[′][y]_[is][the][‘largest’][principal][component][(that][is,] the principal component with the largest variance). This is understandable when the goal is expressed as capturing most of the total variation in the _first_ few principal components. But to avoid confusion with other sections of this paper, we keep the convention of eigenvalues being sorted in increasing order, and then express the goal as capturing most of the total variation in the _largest_ few principal components. 

The _k_ largest principal components in our notation are thus given by _vp[′][y, . . . , v] p[′] −k_ +1 _[y]_ ( _k_ = 1 _, . . . , p_ ). Their (cumulative) fraction captured of the total variation contained in _y_ , denoted by _fk_ (Σ), is given by 

**==> picture [308 x 30] intentionally omitted <==**

The most common rule in deciding how many principal components to retain is to decide on a given fraction of the total variation that one wants to capture, denoted by _ftarget_ , and to then retain the largest _k_ principal components, where _k_ is the smallest integer satisfying _fk_ (Σ) _≥ ftarget_ . Commonly chosen values of _ftarget_ are 70% _,_ 80% _,_ 90%, depending on the context. For obvious reasons, this rule is known as the _cumulative-percentage-of-total-variation_ rule. 

There exist a host of other rules, either analytical or graphical, such as Kaiser’s rule or the scree plot; see Jolliffe (2002, Section 6.1). The vast majority of these rules are also solely based on the eigenvalues ( _τ_ 1 _, . . . , τp_ ). 

The problem is that generally the covariance matrix Σ is unknown. Thus, neither the (population) principal components _vi[′][y]_[ nor their cumulative percentages of total variation] _[ f][k]_[(Σ)] can be used in practice. 

The common solution is to replace Σ with the sample covariance matrix _S_ , computed from a random sample _y_ 1 _, . . . , yn_ , independent of _y_ . Let (( _λ_ 1 _, . . . , λp_ ); ( _u_ 1 _, . . . , up_ )) denote a system of eigenvalues and eigenvectors of _S_ ; it is assumed again that the eigenvalues _λi_ are sorted in increasing order. Then the (sample) principal components of _y_ are given by _u[′]_ 1 _[y, . . . , u][′] p[y]_[.] 

The various rules in deciding how many (sample) principal components to retain are now based on the sample eigenvalues _λi_ . For example, the cumulative-percentage-of-total-variation rule retains the largest _k_ principal components, where _k_ is the smallest integer satisfying _fk_ ( _S_ ) _≥ ftarget_ , with 

**==> picture [309 x 31] intentionally omitted <==**

The pitfall in doing so, unless _p ≪ n_ , is that _λi_ is not a good estimator of the variance of the _i_ th principal component. Indeed, the variance of the _i_ th principal component, _u[′] i[y]_[,][is] given by _u[′] i_[Σ] _[u] i_[rather][than][by] _[λ][i]_[=] _[u][′] i[Su] i_[.][By][design,][for][large][values][of] _[i]_[,][the][estimator] _[λ][i]_ is upward biased for the true variance _u[′] i_[Σ] _[u] i_[,][whereas][for][small][values][of] _[i]_[,][it][is][downward] biased. In other words, the variances of the large principal components are overestimated whereas the variances of the small principal components are underestimated. The unfortunate consequence is that most rules in deciding how many principal components to retain, such as 

16 

the cumulative-percentage-of-total-variation rule, generally retain fewer principal components than really needed. 

## **4.2 Previous Approaches under Large-Dimensional Asymptotics** 

All the previous approaches under large-dimensional asymptotics that we are aware of impose some additional structure on the estimation problem. 

Most works assume a sparseness conditions on the eigenvectors _vi_ or on the covariance matrix Σ; see Amini (2011) for a comprehensive review. 

Mestre (2008), on the other hand and as discussed before, assumes that Σ has only _M_[¯] _≪ p_ distinct eigenvalues and further that the multiplicity of each of the _M_[¯] distinct eigenvalues is known (which implies that the number _M_[¯] is known as well). Furthermore, he needs spectral separation. In this restrictive setting, he is able to construct a consistent estimator of every distinct eigenvalue and its associated eigenspace (that is, the space spanned by all eigenvectors corresponding to a specific distinct eigenvalue). 

## **4.3 Alternative Approach Based on Nonlinear Shrinkage** 

Unlike previous approaches under large-dimensional asymptotics, we do not wish to impose additional structure on the estimation problem. As mentioned before, in such a rotationequivariant setting, consistent (or even improved) estimators of the eigenvectors _vi_ are not available and one must indeed use the sample eigenvectors _ui_ as the loadings. Therefore, as is common practice, the principal components used are the _u[′] i[y]_[.] 

Ideally, the rules in deciding how many principal components to retain should be based on the variances of the principal components given by _u[′] i_[Σ] _[u] i_[.][It][is][important][to][note][that][even] if the population eigenvalues _τi_ were known, the rules should not be based on them. This is because the population eigenvalues _τi_ = _vi[′]_[Σ] _[v][i]_[describe][the][variances][of][the] _[v] i[′][y]_[,][which][are][not] available and thus not used. It seems that this important point has not been realized so far. Indeed, various authors have used PCA as a motivational example in the estimation of the population eigenvalues _τi_ ; for example, see El Karoui (2008), Mestre (2008), and Yao et al. (2012). But unless the population eigenvectors _vi_ are available as well, using the _τi_ is misleading. 

Although, in the absence of additional structure, it is not possible to construct improved principal components, it is possible to accurately estimate the variances of the commonly-used principal components. This is because the variance of the _i_ th principal component is nothing else than the finite-sample-optimal nonlinear shrinkage constant _d[∗] i_[;][see][equation][(3.4).][Its] oracle counterpart _d[or] i_ is given in equation (3.6) and the _bona fide_ counterpart _d_[�] _i_ is given in equation (3.8) in the case _p < n_ and in equation (3.11) in the case _p > n_ . 

Our solution then is to base the various rules in deciding how many principal components to retain on the _d_[�] _i_ in place of the unavailable _d[∗] i_[=] _[u][′] i_[Σ] _[u] i_[.] For example, the cumulativepercentage-of-total-variation rule retains the _k_ largest principal components, where _k_ is the 

**==> picture [46 x 39] intentionally omitted <==**

17 

smallest integer satisfying _fk_ ( _S_[�] ) _≥ ftarget_ , with 

**==> picture [309 x 33] intentionally omitted <==**

**Remark 4.1.** We have taken the total variation to be[�] _[p] m_ =1 _[d] m[∗]_[, and the variation attributable] to the _k_ largest principal components to be[�] _[k] j_ =1 _[d][∗] p−j_ +1[.][In][general,][the][sample][principal] components _u[′] i[y]_[are][not][uncorrelated][(unlike][the][population][principal][components] _[v] i[′][y]_[).][This] means that _u[′] i_[Σ] _[u] j_[can][be][non-zero][for] _[i]_[=] _[j]_[.][Nonetheless,][even][in][this][case,][the][variation] attributable to the _k_ largest principal components is still equal to[�] _[k] j_ =1 _[d][∗] p−j_ +1[,][as][explained] in Appendix B. 

While most applications of PCA seek the principal components with the largest variances, there are also some applications of PCA that seek the principal components with the _smallest_ variances; see Jolliffe (2002, Section 3.4). In the case _p > n_ , a certain number of the _λi_ will be equal to zero, falsely giving the impression that a certain number of the smallest principal components have variance zero. Such applications also highlight the use of replacing the _λi_ with our nonlinear shrinkage constants _d_[�] _i_ , which are always greater than zero. 

## **5 Monte Carlo Simulations** 

In this section, we study the performance of various estimators in settings. 

## **5.1 Estimation of Population Eigenvalues** 

_**τ** n_ . Of major interest to us is the case where all the eigenvalues are or can be distinct; but we also consider the case where they are known or assumed to be grouped into a small number of high-multiplicity clusters. 

## **5.1.1 All Distinct Eigenvalues** 

We consider the following estimators of _**τ** n_ . 

- **Sample:** The sample eigenvalues _λn,i_ . 

- **Lawley:** The bias-corrected sample eigenvalues using the formula of Lawley (1956, Section 4). This transformation may not be monotonic in finite samples. Therefore, we post-process it with an isotonic regression. 

- **El Karoui:** The estimator of El Karoui (2008). It provides an estimator of _Hn_ , not _**τ** n_ , so we derive estimates of the population eigenvalues using ‘smoothed’ quantiles in the spirit of equations (2.17)–(2.16).[3] 

> 3We implemented this estimator to the best of our abilities, following the description in El Karoui (2008). Despite several attempts, we were not able to obtain the original code. 

18 

- 

- _•_ **LW:** Our estimator _**τ** n_ of Theorem 2.2. 

It should be pointed out that the estimator of Lawley (1956) is designed to reduce the finitesample bias of the sample eigenvalues _λn,i_ ; it is not necessarily designed for consistent estimation of _**τ** n_ under large-dimensional asymptotics. 

� Let _τn,i_ denote a generic estimator of _τn,i_ . The evaluation criterion is the dimensionnormalized Euclidian distance between estimated eigenvalues � _**τ** n_ and population eigenvalues _**τ** n_ : 

**==> picture [264 x 65] intentionally omitted <==**

averaged over 1,000 Monte Carlo simulations in each scenario. 

## Convergence 

In the first design, the _i_ th population eigenvalue is equal to _τn,i_ ..= _H −_ 1(( _i −_ 0 _._ 5) _/p_ ) ( _i_ = 1 _, . . . , p_ ), where _H_ is given by the distribution of 1 + 10 _W_ , and _W ∼_ Beta(1 _,_ 10); this distribution is right-skewed and resembles in shape an exponential distribution. The distribution of the random variates comprising the _n × p_ data matrix _Xn_ is real Gaussian. We fix the concentration at _p/n_ = 0 _._ 5 and vary the dimension from _p_ = 30 to _p_ = 1 _,_ 000. The results are displayed in Figure 5.1. 

_c_ = 1/2, _H_ ~ 1 + 10 × Beta(1,10) 

**==> picture [296 x 187] intentionally omitted <==**

**----- Start of picture text -----**<br>
0.7<br>0.6<br>0.5 Sample<br>El Karoui<br>0.4 Lawley<br>LW<br>0.3<br>0.2<br>0.1<br>0<br>0 200 400 600 800 1000<br>Matrix Dimension   p<br>Mean Squared Error<br>**----- End of picture text -----**<br>


Figure 5.1: Convergence of estimated eigenvalues to population eigenvalues in the case where the sample covariance matrix is nonsingular. 

It can be seen that the empirical mean squared error for LW converges to zero, which is in agreement with the proven consistency of Theorem 2.2. For all the other estimators, the average distance from _**τ** n_ appears bounded away from zero. This simulation also shows that dividing by _p_ is indeed the appropriate normalization for the Euclidian norm in equation (2.18), as it drives a wedge between estimators such as the sample eigenvalues that are not consistent and _**τ**_ � _n_ , which is consistent. 

19 

The second design is similar to the design, except that we the concentration at _p/n_ = 2 and now vary the sample size from _n_ = 30 to _n_ = 1 _,_ 000 instead of the dimension. In this design, the sample covariance matrix is always singular. The results are displayed in Figure 5.2 and are qualitatively similar. Again, LW is the only estimator that appears to be consistent. Notice the vertical scale: the difference between El Karoui and LW is of the same order of magnitude as in Figure 5.1, but Sample and Lawley are vastly more erroneous now. 

**==> picture [336 x 200] intentionally omitted <==**

**----- Start of picture text -----**<br>
 c   = 2,   H   ~ 1 + 10 × Beta(1,10)<br>5<br>4<br>Sample<br>El Karoui<br>3 Lawley<br>LW<br>2<br>1<br>0<br>0 200 400 600 800 1000<br>Sample Size   n<br>Mean Squared Error<br>**----- End of picture text -----**<br>


Figure 5.2: Convergence of estimated eigenvalues to population eigenvalues in the case where the sample covariance matrix is singular. 

## Condition Number 

In the third design, the focus is on the condition number. The _i_ th population eigenvalue is still _τn,i_[..] = _H[−]_[1] (( _i −_ 0 _._ 5) _/p_ ) ( _i_ = 1 _, . . . , p_ ), but _H_ is now given by the distribution of _a_ + 10 _W_ , where _W ∼_ Beta(1 _,_ 10), and _a ∈_ [0 _,_ 7]. As a result, the smallest eigenvalue approaches _a_ , and the previously-used distribution for _H_ is included as a special case when _a_ = 1. The condition number decreases in _a_ from approximately 10 _,_ 000 to 2 _._ 4. 

We use _n_ = 1 _,_ 600 and _p_ = 800, so that _p/n_ = 0 _._ 5. The random variates are still real Gaussian. The results are displayed in Figure 5.3. It can be seen that Sample and Lawley perform quite well for values of _a_ near zero (that is, for very large condition numbers) but their performance gets worse as _a_ increases (that is, as the condition number decreases). On the other hand, the performance of El Karoui is more stable across all values of _a_ , though relatively bad. The performance of LW is uniformly the best and also stable across _a_ . 

**==> picture [46 x 39] intentionally omitted <==**

20 

**==> picture [336 x 200] intentionally omitted <==**

**----- Start of picture text -----**<br>
 c   = 1/2,   H   ~   a   + 10 × Beta(1,10)<br>0.75<br>Sample<br>El Karoui<br>Lawley<br>LW<br>0.5<br>0.25<br>0<br>0 1 2 3 4 5 6 7<br>Lower Bound of Support of Population Eigenvalues   a<br>Mean Squared Error<br>**----- End of picture text -----**<br>


Figure 5.3: of the condition number on the mean squared error between estimated and population eigenvalues. 

## Shape of the Distribution 

In the fourth design, we consider a wide variety of shapes of _H_ , which is now given by the distribution of 1+10 _W_ , where _W_ follows a Beta distribution with parameters _{_ (1 _,_ 1) _,_ (1 _,_ 2) _,_ (2 _,_ 1) _,_ (1 _._ 5 _,_ 1 _._ 5) _,_ (0 _._ 5 _,_ 0 _._ 5) _,_ (5 _,_ 5) _,_ (5 _,_ 2) _,_ (2 _,_ 5) _}_ ; see Figure 7 of Ledoit and Wolf (2012) for a graphical representation of the corresponding densities. Always again, the _i_ th population eigenvalue is _τn,i_[..] = _H[−]_[1] (( _i −_ 0 _._ 5) _/p_ ) ( _i_ = 1 _, . . . , p_ ). 

We use _n_ = 1 _,_ 600 and _p_ = 800, so that _p/n_ = 0 _._ 5. The random variates are real Gaussian. The results are presented in Table 5.1. It can be seen that LW is uniformly best and Sample is uniformly worst. There is no clear-cut ranking for the remaining two estimators. On average, Lawley is second best, followed by El Karoui. 

|Parameters|LW|Sample|El Karoui|Lawley|
|---|---|---|---|---|
|(1_,_1)|0_._15|6_._70|2_._65|0_._66|
|(1_,_2)|0_._06|2_._58|1_._65|0_._27|
|(2_,_1)|0_._16|15_._59|2_._23|2_._61|
|(1_._5_,_1_._5)|0_._09|7_._07|2_._03|0_._93|
|(0_._5_,_0_._5)|0_._08|7_._04|2_._87|0_._53|
|(5_,_5)|0_._08|9_._52|1_._02|2_._13|
|(5_,_2)|0_._12|20_._93|1_._39|4_._90|
|(2_,_5)|0_._08|2_._59|0_._87|0_._46|
|Average|0_._10|9_._00|1_._84|1_._56|



Table 5.1: Mean squared error between estimated and population eigenvalues. 

21 

## Heavy Tails 

So far, the variates making up the data matrix _Xn_ always had a Gaussian distribution. It is also of interest to consider a heavy-tailed distribution instead. We return to the first design with _n_ = 1600 and _p_ = 800, so that _p/n_ = 0 _._ 5. In addition to the Gaussian distribution, which can be viewed as a _t_ -distribution with infinite degrees of freedom, we also consider a the _t_ -distribution with three degrees of freedom (scaled to have unit variance). The results are presented in Table 5.2. It can be seen that all estimators perform worse when the degrees of freedom are changed from infinity to three, but LW is still by far the best. 

|Degrees of Freedom<br>LW<br>Sample<br>El Karoui<br>Lawley<br>3<br>0_._21<br>4_._97<br>4_._02<br>4_._41<br>_∞_<br>0_._01<br>0_._59<br>0_._27<br>0_._14|Degrees of Freedom<br>LW<br>Sample<br>El Karoui<br>Lawley<br>3<br>0_._21<br>4_._97<br>4_._02<br>4_._41<br>_∞_<br>0_._01<br>0_._59<br>0_._27<br>0_._14|Degrees of Freedom<br>LW<br>Sample<br>El Karoui<br>Lawley<br>3<br>0_._21<br>4_._97<br>4_._02<br>4_._41<br>_∞_<br>0_._01<br>0_._59<br>0_._27<br>0_._14|Degrees of Freedom<br>LW<br>Sample<br>El Karoui<br>Lawley<br>3<br>0_._21<br>4_._97<br>4_._02<br>4_._41<br>_∞_<br>0_._01<br>0_._59<br>0_._27<br>0_._14|Degrees of Freedom<br>LW<br>Sample<br>El Karoui<br>Lawley<br>3<br>0_._21<br>4_._97<br>4_._02<br>4_._41<br>_∞_<br>0_._01<br>0_._59<br>0_._27<br>0_._14|
|---|---|---|---|---|
|Degrees of Freedom|LW|Sample|El Karoui|Lawley|
|3|0_._21|4_._97|4_._02|4_._41|
|_∞_|0_._01|0_._59|0_._27|0_._14|



Table 5.2: Mean squared error between estimated and population eigenvalues. 

## **5.1.2 Clustered Eigenvalues** 

We are mainly interested in the case where the population eigenvalues are or can be distinct, but it is also worthwhile seeing how (an adapted version of) our estimator of _**τ** n_ compares to the one of Mestre (2008) in the setting where the population eigenvalues are known or assumed to be grouped into a small number of high-multiplicity clusters. 

¯ Let _γ_ 1 _< γ_ 2 _< · · · < γM_[denote][the][set][of][pairwise][eigenvalues][of][the][population] covariance matrix Σ, where _M_[¯] is the number of distinct population eigenvalues (1 _≤ M_[¯] _< p_ ). _M_ Each of the eigenvalues _γj_ has known multiplicity _Kj_ ( _j_ = 1 _, . . . , M_[¯] ), so that _p_ =[�] _j_[¯] =1 _[K][j]_[.] (Knowing the multiplicities of the eigenvalues _γj_ comes from knowing their masses _mj_ in the limiting spectral distribution _H_ , as assumed in Mestre (2008): _Kj/p_ = _mj_ .) 

Then the optimization problem in Theorem 2.1 becomes: 

**==> picture [358 x 87] intentionally omitted <==**

We consider the following estimators of _**τ** n_ . 

- **Traditional:** _γj_ is estimated by the average of all corresponding sample eigenvalues _λn,i_ ; under the condition of spectral separation assumed in Mestre (2008), it is known which _γj_ corresponds to which _λn,i_ . 

- **Mestre:** The estimator defined in Mestre (2008, Theorem 3). 

- **LW:** Our modified estimator as defined in (5.2)–(5.4). 

22 

The mean squared error criterion (5.1) specializes in this setting to 

**==> picture [86 x 35] intentionally omitted <==**

We report the average MSE over 1,000 Monte Carlo simulations in each scenario. 

## Convergence 

The first design is based on Tables I and II of Mestre (2008). The distinct population eigenvalues are ( _γ_ 1 _, γ_ 2 _, γ_ 3 _, γ_ 4) = (1 _,_ 7 _,_ 15 _,_ 25) with respective multiplicities ( _K_ 1 _, K_ 2 _, K_ 3 _, K_ 4) = ( _p/_ 2 _, p/_ 4 _, p/_ 8 _, p/_ 8). The distribution of the random variates comprising the _n × p_ data matrix _Xn_ is circular symmetric complex Gaussian, as in Mestre (2008). We fix the concentration at _p/n_ = 0 _._ 32 and vary the dimension from _p_ = 8 to _p_ = 1 _,_ 000; the lower end _p_ = 8 corresponds to Table I in Mestre (2008), while the upper end _p_ = 1 _,_ 000 corresponds to Table II in Mestre (2008). The results are displayed in Figure 5.4. It can be seen that the average MSE of both Mestre and LW converges to zero, and that the performance of the two estimators is nearly indistinguishable. On the other hand, Traditional is seen to be inconsistent, as its MSE remains bounded away from zero. 

**==> picture [336 x 200] intentionally omitted <==**

**----- Start of picture text -----**<br>
Concentration Ratio:   c   = 0.32<br>1<br>10<br>0<br>10<br>−1<br>10<br>−2<br>10<br>−3<br>10 Traditional<br>Mestre<br>LW<br>−4<br>10<br>0 200 400 600 800 1000<br>Matrix Dimension   p<br>Mean Squared Error (Log Scale)<br>**----- End of picture text -----**<br>


Figure 5.4: Convergence of estimated eigenvalues to population eigenvalues when eigenvalues are grouped into a small number of high-multiplicity clusters. 

## Performance When One Eigenvalue Is Isolated 

The second design is based on Table III of Mestre (2008). The distinct population eigenvalues are ( _γ_ 1 _, γ_ 2 _, γ_ 3 _, γ_ 4) = (1 _,_ 7 _,_ 15 _,_ 25) with multiplicities ( _K_ 1 _, K_ 2 _, K_ 3 _, K_ 4) = (160 _,_ 80 _,_ 79 _,_ 1). There is a single ‘isolated’ large eigenvalue. The distribution of the random variates comprising the _n × p_ data matrix _Xn_ is circular symmetric complex Gaussian, as in Mestre (2008). We use _n_ = 1 _,_ 000 and _p_ = 320, so that _p/n_ = 0 _._ 32. The averages and the standard deviations of the estimates _γ_ � _j_ over 10,000 Monte Carlos simulations are presented in Table 5.3; note here that 

23 

the numbers for Traditional and Mestre have been directly copied from Table III of Mestre (2008). The inconsistency of Traditional is again apparent. In terms of estimating ( _γ_ 1 _, γ_ 2 _, γ_ 3), the performance of Mestre and LW is nearly indistinguishable. In terms of estimating _γ_ 4, Mestre has a smaller bias (in absolute value) while LW has a smaller standard deviation; combining the two criteria yields a mean squared error of (25 _−_ 24 _._ 9892)[2] + 1 _._ 0713[2] = 1 _._ 1478 for Mestre and a mean squared error of (25 _−_ 24 _._ 9238)[2] + 0 _._ 8898[2] = 0 _._ 7976 for LW. 

|||Traditional|Traditional|Mestre|Mestre|LW|LW|
|---|---|---|---|---|---|---|---|
|Eigenvalue|Multiplicity|Mean|Std. Dev.|Mean|Std. Dev.|Mean|Std. Dev.|
|_γ_1 = 1|160|0_._8210|0_._0023|0_._9997|0_._0032|1_._0006|0_._0034|
|_γ_2 = 7|80|6_._1400|0_._0208|6_._9942|0_._0343|7_._0003|0_._0319|
|_γ_3 = 15|79|16_._1835|0_._0514|14_._9956|0_._0681|14_._9995|0_._0580|
|_γ_4 = 25|1|28_._9104|0_._7110|24_._9892|1_._0713|24_._9238|0_._8898|



Table 5.3: Empirical mean and standard deviation of the eigenvalue estimator of Mestre (2008), sample eigenvalues, and the proposed estimator. The first six columns are copied from Table III of Mestre (2008). Results are based on 10 _,_ 000 Monte Carlo simulations with circularly symmetric complex Gaussian random variates. 

**==> picture [46 x 39] intentionally omitted <==**

## **5.2 Covariance Matrix Estimation** 

As detailed in Section 3.1, the optimal estimator in the class of rotation-equivariant estimators is given by _Sn[∗]_[as][defined][in][(3.5).] As the benchmark, we use the linear shrinkage estimator of Ledoit and Wolf (2004) instead of the sample covariance matrix. We do this because the linear shrinkage estimator has become the _de facto_ standard among leading researchers because of its simplicity, accuracy, and good conditioning properties. It has been used in several fields of statistics, such as linear regression with a large number of regressors (Anatolyev, 2012), linear discriminant analysis (Pedro Duarte Silva, 2011), factor analysis (Lin and Bentler, 2012), unit root tests (Demetrescu and Hanck, 2012), and vector autoregressive models (Huang and Schneider, 2011), among others. Beyond pure statistics, the linear shrinkage estimator has been applied in finance for portfolio selection (Tsagaris et al., 2012) and tests of asset pricing models (Khan, 2008); in signal processing for cellular phone transmission (Nguyen et al., 2011) and radar detection (Wei et al., 2011); and in biology for neuroimaging (Varoquaux et al., 2010), genetics (Lin et al., 2012), cancer research (Pyeon et al., 2007), and psychiatry (Markon, 2010). It has also been used in such varied applications as physics (Pirkl et al., 2012), chemistry (Guo et al., 2012), climatology (Ribes et al., 2009), oil exploration (Sætrom et al., 2012), road safety research (Haufe et al., 2011), etc. In summary, the comparatively poor performance of the sample covariance matrix and the popularity of the linear shrinkage estimator justify taking the latter as the benchmark. 

24 

The improvement of the nonlinear shrinkage estimator _S_[�] _n_ over the linear shrinkage estimator of Ledoit and Wolf (2004), denoted by _Sn_ , will be measured by how closely this estimator approximates the finite-sample optimal estimator _Sn[∗]_[relative][to] _Sn_ . More specifically, we report the Percentage Relative Improvement in Average Loss (PRIAL), which is defined as 

**==> picture [359 x 42] intentionally omitted <==**

where Σ[�] _n_ is an arbitrary estimator of Σ _n_ . By definition, the PRIAL of _Sn_ is 0% while the PRIAL of _Sn[∗]_[is][100%.] 

We consider the following estimators of Σ _n_ . 

- **LW (2012) Estimator:** The nonlinear shrinkage estimator of Ledoit and Wolf (2012); this version only works for the case _p < n_ . 

- **New Nonlinear Shrinkage Estimator:** The new nonlinear shrinkage estimator of Section 3.2; this version works across both cases _p < n_ and _p > n_ . 

- **Oracle:** The (infeasible) oracle estimator of Section 3.1. 

## Convergence 

In our design, 20% of the population eigenvalues are equal to 1, 40% are equal to 3, and 40% are equal to 10. This is a particularly interesting and difficult example introduced and analyzed in detail by Bai and Silverstein (1998); it has also been used in previous Monte Carlo simulations by Ledoit and Wolf (2012). The distribution of the random variates comprising the _n × p_ data matrix _Xn_ is real Gaussian. We study convergence of the various estimators by keeping the concentration _p/n_ fixed while increasing the sample size _n_ . We consider the three cases _p/n_ = 0 _._ 5 _,_ 1 _,_ 2; as discussed in Remark 3.2, the case _p/n_ = 1 is not covered by the mathematical treatment. The results are displayed in Figure 5.5, which shows empirical PRIAL’s across 1,000 Monte Carlo simulations (one panel for each case _p/n_ = 0 _._ 5 _,_ 1 _,_ 2). It can be seen that the new nonlinear shrinkage estimator always outperforms linear shrinkage with its PRIAL converging to 100%, though slower than the oracle estimator. As expected, the relative improvement over the linear shrinkage estimator is inversely related to the concentration ratio; also see Figure 4 of Ledoit and Wolf (2012). In the case _p < n_ , it can also be seen that the new nonlinear shrinkage estimator slightly outperforms the earlier nonlinear shrinkage estimator of Ledoit and Wolf (2012). Last but not least, although the case _p_ = _n_ is not covered by the mathematical treatment, it is also dealt with successfully in practice by the new nonlinear shrinkage estimator. 

**==> picture [46 x 39] intentionally omitted <==**

25 

**==> picture [315 x 555] intentionally omitted <==**

**----- Start of picture text -----**<br>
p / n   = 1/2<br>100%<br>80%<br>60%<br>40%<br>20%  Oracle<br>New Nonlinear Shrinkage Estimator<br>LW (2012) Estimator<br>0%<br>30 40 50 60 70 80 90 100 120 140 160 180 200<br>Matrix Dimension   p<br>p / n   = 1<br>100%<br>80%<br>60%<br>40%<br>20%<br>Oracle<br>New Nonlinear Shrinkage Estimator<br>0%<br>30  40  50  60  70  80  90  100 120 140 160 180 200<br>Matrix Dimension   p<br>p / n   = 2<br>100%<br>80%<br>60%<br>40%<br>20%<br>Oracle<br>New Nonlinear Shrinkage Estimator<br>0%<br>30 40 50 60 70 80 90 100 120 140 160 180 200<br>Sample Size   n<br>PRIAL vs. Linear Shrinkage<br>PRIAL vs. Linear Shrinkage<br>PRIAL vs. Linear Shrinkage<br>**----- End of picture text -----**<br>


Figure 5.5: Percentage Improvement in Average Loss (PRIAL) according to the Frobenius norm of nonlinear versus linear shrinkage estimation of the covariance matrix. 

**==> picture [46 x 39] intentionally omitted <==**

26 

## **5.3 Principal Component Analysis** 

Recall that in Section 4 on principal component analysis we dropped the subscript _n_ always, and so the same will be done in this section. 

In our design, the _i_ th population eigenvalue is equal to _τi_ = _H[−]_[1] (( _i −_ 0 _._ 5) _/p_ ) ( _i_ = 1 _, . . . , p_ ), where _H_ is given by the distribution of 1 + 10 _W_ , and _W ∼_ Beta(1 _,_ 10) The distribution of the random variates comprising the _n × p_ data matrix _Xn_ is Gaussian. We consider the two cases ( _n_ = 200 _, p_ = 100) and ( _n_ = 100 _, p_ = 200), so the concentration is _p/n_ = 0 _._ 5 or _p/n_ = 2. 

Let _y ∈_ R _[p]_ be a random vector with covariance matrix Σ, drawn independently from the sample covariance matrix _S_ . The out-of-sample variance of the _i_ th (sample) principal component, _u[′] i[y]_[,][is][given][by] _[d][∗] i_ ..= _u′i_[Σ] _[u] i_[;][see][(3.4).][By][our][convention,][the] _[d][∗] i_[are][sorted][in] increasing order. 

We consider the following estimators of _d[∗] i_ 

**==> picture [8 x 6] intentionally omitted <==**

- **Sample:** The estimator of _d[∗] i_[is][the] _[i]_[th][sample][eigenvalue,] _[λ][i]_[.] 

- **Population:** The estimator of _d[∗] i_[is][the] _[i]_[th][population][eigenvalue,] _[τ][i]_[;][this][estimator][is] not feasible but is included for educational purposes nevertheless. 

- **LW:** The estimator of _d[∗] i_[is the nonlinear shrinkage quantity] _[d]_[�] _[i]_[as given in equation (3.8)] in the case _p < n_ and in equation (3.11) in the case _p > n_ . 

Let _d_[�] _i_ be a generic estimator of _d[∗] i_[.][First,][we][are][plotting] 

**==> picture [89 x 33] intentionally omitted <==**

as a function of _k_ , averaged over 1,000 Monte Carlo simulations. The quantity _f_[�] _k_ serves as an estimator of _fk_ , the fraction of the total variation in _y_ that is explained by the _k_ largest principal components: 

**==> picture [89 x 31] intentionally omitted <==**

The results are displayed in Figure 5.6 (one panel for each case _p/n_ = 0 _._ 5 _,_ 2.) The upward bias of Sample is apparent, while LW is very close to the Truth. Moreover, Population is also upward biased (though not as much as Sample): the important message is that even if the population eigenvalues were known, they should not be used to judge the variances of the (sample) principal components. As expected, the differences between Sample and LW increase with the concentration _p/n_ ; the same is true for the differences between Population and LW. 

**==> picture [46 x 39] intentionally omitted <==**

27 

**==> picture [336 x 401] intentionally omitted <==**

**----- Start of picture text -----**<br>
n  = 200 Observations,   p  = 100 Variables<br>100<br>80<br>60<br>40<br>Sample<br>20 Population<br>LW<br>Truth<br>0<br>0 20 40 60 80 100<br>Number of Largest Principal Components  k<br>n  = 100 Observations,   p  = 200 Variables<br>100<br>80<br>60<br>40<br>Sample<br>20 Population<br>LW<br>Truth<br>0<br>0 50 100 150 200<br>Number of Largest Principal Components  k<br>% of Total Variation Explained<br>% of Total Variation Explained<br>**----- End of picture text -----**<br>


Figure 5.6: Comparison between estimators of the percentage of total variation explained by the top principal components. 

Figure 5.6 shows how close the estimator _f_[�] _k_ is to the truth _fk_ on average. But it does not necessarily answer how close the cumulative-percentage-of-total-variation rule based on _f_[�] _k_ is to the rule based on _fk_ . For a given percentage ( _q ×_ 100)%, with _q ∈_ (0 _,_ 1), let 

**==> picture [284 x 14] intentionally omitted <==**

In words, _k_ ( _q_ ) is the (smallest) number of the largest principal components that must be retained to explain ( _q ×_ 100)% of the total variation and[�] _k_ ( _q_ ) is an estimator of this quantity. We are then also interested in the Root Mean Squared Error (RMSE) of[�] _k_ ( _q_ ), defined as 

**==> picture [150 x 29] intentionally omitted <==**

for the values of _q_ most commonly used in practice, namely _q_ = 0 _._ 7 _,_ 0 _._ 8 _,_ 0 _._ 9. We compute empirical RMSEs across 1,000 Monte Carlo simulations. The results are presented in Table 5.4. 

28 

It can be seen that in each scenario, Sample has the largest RMSE and LW has the smallest RMSE; in particular LW is highly accurate not only relative to Sample but also in an absolute sense. (The quantity _k_ ( _q_ ) is a random variable, since it depends on the sample eigenvalues _ui_ ; but the general magnitude of _k_ ( _q_ ) for the various scenarios can be judged from Figure 5.6) 

||||||||||
|---|---|---|---|---|---|---|---|---|
|_q_|Sample|Population|LW||_q_|Sample|Population|LW|
|_n_ = 200_, p_ = 100|||||_n_ = 100_, p_ = 200||||
|70%|26_._9|9_._1|0_._8||70%|96_._5|25_._4|1_._4|
|80%|27_._9|8_._0|0_._8||80%|107_._3|21_._0|0_._9|
|90%|24_._4|5_._0|0_._6||90%|114_._0|13_._0|0_._7|



Table 5.4: Empirical Root Mean Squared Error (RMSE) of various estimates,[�] _k_ ( _q_ ), of the number of largest principal components that must be retained, _k_ ( _q_ ), to explain ( _q ×_ 100)% of the total variation. Based on 1,000 Monte Carlo simulations. 

## **6 Empirical Application** 

As an empirical application, we study principal component analysis (PCA) in the context of stock return data. Principal components of a return vector of a cross section of _p_ stocks are used for risk analysis and portfolio selection by finance practitioners; for example, see Roll and Ross (1980) and Connor and Korajczyk (1993). 

We use the _p_ = 30 _,_ 60 _,_ 240 _,_ 480 largest stocks, as measured by their market value at the beginning of 2011, that have a complete return history from January 2002 until December 2011. As is customary in many financial applications, such as portfolio selection, we use monthly data. Consequently, the sample size for the ten-year history is _n_ = 120 and the concentration is _p/n_ = 0 _._ 25 _,_ 0 _._ 5 _,_ 2 _,_ 4. 

It is of crucial interest how much of the total variation in the _p_ -dimensional return vector is explained by the _k_ largest principal components. We compare the approach based on the sample covariance matrix, defined in equation (4.2) and denoted by Sample, to that of nonlinear shrinkage, defined in equation 4.3 and denoted by LW. The results are displayed in Figure 6.1. It can be seen that Sample is overly optimistic compared to LW and, as expected, the differences between the two methods increase with the concentration _p/n_ . 

**==> picture [46 x 39] intentionally omitted <==**

29 

**==> picture [422 x 421] intentionally omitted <==**

**----- Start of picture text -----**<br>
n  = 120 Observations,  p  = 30 Stocks n  = 120 Observations,  p  = 60 Stocks<br>100 100<br>90 90<br>80 80<br>70 70<br>60 60<br>50 50<br>40 40<br>30 30<br>20 20<br>10 Sample 10 Sample<br>LW LW<br>0 0<br>0 5 10 15 20 25 30 0 10 20 30 40 50 60<br>Number of Largest Principal Components  k Number of Largest Principal Components  k<br>n  = 120 Observations,  p  = 240 Stocks n  = 120 Observations,  p  = 480 Stocks<br>100 100<br>90 90<br>80 80<br>70 70<br>60 60<br>50 50<br>40 40<br>30 30<br>20 20<br>10 Sample 10 Sample<br>LW LW<br>0 0<br>0 50 100 150 200 0 50 100 150 200 250 300 350 400 450<br>Number of Largest Principal Components  k Number of Largest Principal Components  k<br>% of Total Variation Explained % of Total Variation Explained<br>% of Total Variation Explained % of Total Variation Explained<br>**----- End of picture text -----**<br>


Figure 6.1: Percentage of total variation explained by the _k_ largest principal components of stock returns: estimates based on the sample covariance matrix (Sample) compared to those based on nonlinear shrinkage (LW). 

In addition to the visual analysis, the can also be presented via the cumulativepercentage-of-total-variation rule to decide how many of the largest principal components to retain; see Section 4. The results are presented in Table 6.1. It can be seen again that Sample is overly optimistic compared to LW and retains much fewer principal components. Again, as expected, the differences between the two methods increase with the concentration _p/n_ . 

**==> picture [46 x 39] intentionally omitted <==**

30 

|_fTarget_|LW|Sample||_fTarget_|LW|Sample||
|---|---|---|---|---|---|---|---|
|_n_ = 120_, p_ = 30||||_n_ = 120_, p_ = 60||||
|70%|8|6||70%|14|9||
|80%|12|9||80%|23|15||
|90%|19|15||90%|36|24||
|_n_ = 120_, p_ = 240||||_n_ = 120_, p_ = 480||||
|70%|44|16||70%|56|20||
|80%|91|28||80%|193|34||
|90%|164|48||90%|337|59||



Table 6.1: Number of _k_ largest principal components to retain according to the cumulativepercentage-of-total-variation rule. The rule is based either on the sample covariance matrix (Sample) or on nonlinear shrinkage (LW). 

## **7 Conclusion** 

The analysis of large-dimensional data sets is becoming more and more common. For many statistical problems, the classic textbook methods no longer work well in such settings. Two cases in point are covariance matrix estimation and principal component analysis, both cornerstones of multivariate analysis. 

The classic estimator of the covariance matrix is the sample covariance matrix. It is unbiased and the maximum-likelihood estimator under normality. But when the dimension is not small compared to the sample size, the sample covariance matrix contains too much estimation error and is ill-conditioned; when the dimension is larger than the sample size, it is not even invertible anymore. 

The variances of the principal components (which are obtained from the sample eigenvectors) are no longer accurately estimated by the sample eigenvalues. In particular, the sample eigenvalues overestimate the variances of the ‘large’ principal components. As a result the common rules in determining how many principal components to retain generally select too few of them. 

In the absence of strong structural assumptions on the true covariance matrix, such as sparseness or a factor model, a common remedy for both statistical problems is _nonlinear shrinkage_ of the sample eigenvalues. The optimal shrinkage formula delivers an estimator of the covariance matrix that is finite-sample optimal with respect to the Frobenius norm in the class of rotation-equivariant estimators. The _same_ shrinkage formula also gives the variances of the (sample) principal components. It is noteworthy that the optimal shrinkage formula is different from the population eigenvalues: even if they were available, one should not use them for the ends of covariance matrix estimation and PCA. 

31 

Unsurprisingly, the optimal nonlinear shrinkage formula is not available, since it depends on population quantities. But an asymptotic counterpart, denoted _oracle shrinkage_ , can be estimated consistently. In this way, _bona fide_ nonlinear shrinkage estimation of covariance matrices and improved PCA result. 

The key to the consistent estimation of the oracle shrinkage is the consistent estimation of the population eigenvalues. This problem is challenging and interesting in its own right, solving a host of additional statistical problems. Our proposal to this end is the first one that does not make strong assumptions on the distribution of the population eigenvalues, has proven consistency, and also works well in practice. 

sample properties and outperform methods that have been previously suggested in the literature. 

## **References** 

- Amini, A. A. (2011). High-dimensional principal component analysis. Technical Report UCB/EECS-2011-104, Department of Electrical Engineering and Computer Sciences, University of California at Berkeley. 

- Anatolyev, S. (2012). Inference in regression models with many regressors. _Journal of Econometrics_ , 170(2):368–382. 

- Bai, Z. D. and Silverstein, J. W. (1998). No eigenvalues outside the suppport of the limiting spectral distribution of large-dimensional random matrices. _Annals of Probability_ , 26(1):316–345. 

- Bai, Z. D. and Silverstein, J. W. (1999). Exact separation of eigenvalues of large-dimensional sample covariance matrices. _Annals of Probability_ , 27(3):1536–1555. 

- Bai, Z. D. and Silverstein, J. W. (2010). _Spectral Analysis of Large-Dimensional Random Matrices_ . Springer, New York, second edition. 

- Bickel, P. J. and Freedman, D. A. (1981). Asymptotic theory for the bootstrap. _Annals of Statistics_ , 9(6):1196–1217. 

- Bickel, P. J. and Levina, E. (2008). Regularized estimation of large covariance matrices. _Annals of Statistics_ , 36(1):199–227. 

- Connor, G. and Korajczyk, R. A. (1993). A test for the number of factors in an approximate factor model. _Journal of Finance_ , 48:1263–1291. 

- Demetrescu, M. and Hanck, C. (2012). A simple nonstationary-volatility robust panel unit root test. _Economics Letters_ , 117(1):10–13. 

- El Karoui, N. (2008). Spectrum estimation for large dimensional covariance matrices using random matrix theory. _Annals of Statistics_ , 36(6):2757–2790. 

32 

- Fan, J., Fan, Y., and Lv, J. (2008). High dimensional covariance matrix estimation using a factor model. _Journal of Econometrics_ , 147(1):186–197. 

- Gill, P. E., Murray, W., and Saunders, M. A. (2002). SNOPT: An SQP algorithm for large-scale constrained optimization. _SIAM Journal on Optimization_ , 12(4):979–1006. 

- Guo, S.-M., He, J., Monnier, N., Sun, G., Wohland, T., and Bathe, M. (2012). Bayesian approach to the analysis of fluorescence correlation spectroscopy data II: Application to simulated and in vitro data. _Analytical Chemistry_ , 84(9):3880–3888. 

- Haufe, S., Treder, M., Gugler, M., Sagebaum, M., Curio, G., and Blankertz, B. (2011). EEG potentials predict upcoming emergency brakings during simulated driving. _Journal of Neural Engineering_ , 8(5). 

- Hotelling, H. (1933). Analysis of a complex of statistical variables into principal components. _Journal of Educational Psychology_ , 24(6):417–441, 498–520. 

- Huang, T.-K. and Schneider, J. (2011). Learning auto-regressive models from sequence and non-sequence data. In Shawe-Taylor, J., Zemel, R., Bartlett, P., Pereira, F., and Weinberger, K., editors, _Advances in Neural Information Processing Systems 24_ , pages 1548–1556. The MIT Press, Cambridge. 

- Jolliffe, I. T. (2002). _Principal Component Analysis_ . Springer, New York, second edition. 

- Khan, M. (2008). Are accruals mispriced? Evidence from tests of an intertemporal capital asset pricing model. _Journal of Accounting and Economics_ , 45(1):55–77. 

- Lawley, D. N. (1956). A general method for approximating to the distribution of likelihood ratio criteria. _Biometrika_ , 43(3/4):295–303. 

- Ledoit, O. and P´ech´e, S. (2011). Eigenvectors of some large sample covariance matrix ensembles. _Probability Theory and Related Fields_ , 150(1–2):233–264. 

- Ledoit, O. and Wolf, M. (2004). A well-conditioned estimator for large-dimensional covariance matrices. _Journal of Multivariate Analysis_ , 88(2):365–411. 

- Ledoit, O. and Wolf, M. (2012). Nonlinear shrinkage estimation of large-dimensional covariance matrices. _Annals of Statistics_ , 40(2):1024–1060. 

- Lin, J. and Bentler, P. (2012). A third moment adjusted test statistic for small sample factor analysis. _Multivariate Behavioral Research_ , 47(3):448–462. 

- Lin, J.-A., Zhu, H. b., Knickmeyer, R., Styner, M., Gilmore, J., and Ibrahim, J. (2012). Projection regression models for multivariate imaging phenotype. _Genetic Epidemiology_ , 36(6):631–641. 

- Marˇcenko, V. A. and Pastur, L. A. (1967). Distribution of eigenvalues for some sets of random matrices. _Sbornik: Mathematics_ , 1(4):457–483. 

33 

- Markon, K. (2010). Modeling psychopathology structure: A symptom-level analysis of axis I and II disorders. _Psychological Medicine_ , 40(2):273–288. 

- Mestre, X. (2008). Improved estimation of eigenvalues and eigenvectors of covariance matrices using their sample estimates. _IEEE Transactions on Information Theory_ , 54(11):5113–5129. 

- Nguyen, L., Rheinschmitt, R., Wild, T., and Brink, S. (2011). Limits of channel estimation and signal combining for multipoint cellular radio (comp). In _Wireless Communication Systems (ISWCS), 2011 8th International Symposium on_ , pages 176–180. IEEE. 

- Pearson, K. (1901). On line and planes of closest fit to systems of points in space. _Philosophical Magazine (Series 6)_ , 2(11):559–572. 

- Pedro Duarte Silva, A. (2011). Two-group classification with high-dimensional correlated data: A factor model approach. _Computational Statistics and Data Analysis_ , 55(11):2975–2990. 

- Perlman, M. D. (2007). _STAT 542: Multivariate Statistical Analysis_ . University of Washington (On-Line Class Notes), Seattle, Washington. 

- Pirkl, R., Remley, K., and Patan, C. (2012). Reverberation chamber measurement correlation. _IEEE Transactions on Electromagnetic Compatibility_ , 54(3):533–545. 

- Pyeon, D., Newton, M., Lambert, P., Den Boon, J., Sengupta, S., Marsit, C., Woodworth, C., Connor, J., Haugen, T., Smith, E., Kelsey, K., Turek, L., and Ahlquist, P. (2007). Fundamental differences in cell cycle deregulation in human papillomavirus-positive and human papillomavirus-negative head/neck and cervical cancers. _Cancer Research_ , 67(10):4605–4619. 

- Rajaratnam, B., Massam, H., and Carvalho, C. M. (2008). Flexible covariance estimation in graphical Gaussian models. _Annals of Statistics_ , 36(6):2818–2849. 

- Ribes, A., Azas, J.-M., and Planton, S. (2009). Adaptation of the optimal fingerprint method for climate change detection using a well-conditioned covariance matrix estimate. _Climate Dynamics_ , 33(5):707–722. 

- Roll, R. and Ross, S. A. (1980). An empirical investigation of the arbitrage pricing theory. _Journal of Finance_ , 35:1073–1103. 

- Sætrom, J., Hove, J., Skjervheim, J.-A., and Vabø, J. (2012). Improved uncertainty quantification in the ensemble Kalman filter using statistical model-selection techniques. _SPE Journal_ , 17(1):152–162. 

- Silverstein, J. W. (1995). Strong convergence of the empirical distribution of eigenvalues of large-dimensional random matrices. _Journal of Multivariate Analysis_ , 55:331–339. 

- Silverstein, J. W. and Bai, Z. D. (1995). On the empirical distribution of eigenvalues of a class of large-dimensional random matrices. _Journal of Multivariate Analysis_ , 54:175–192. 

34 

- Silverstein, J. W. and Choi, S. I. (1995). Analysis of the limiting spectral distribution of large-dimensional random matrices. _Journal of Multivariate Analysis_ , 54:295–309. 

- Stein, C. (1975). Estimation of a covariance matrix. Rietz lecture, 39th Annual Meeting IMS. Atlanta, Georgia. 

- Stein, C. (1986). Lectures on the theory of estimation of many parameters. _Journal of Mathematical Sciences_ , 34(1):1373–1403. 

- Tsagaris, T., Jasra, A., and Adams, N. (2012). Robust and adaptive algorithms for online portfolio selection. _Quantitative Finance_ , 12(11):1651–1662. 

- Varoquaux, G., Gramfort, A., Poline, J.-B., and Thirion, B. (2010). Brain covariance selection: better individual functional connectivity models using population prior. In Lafferty, J., Williams, C. K. I., Shawe-Taylor, J., Zemel, R., and Culotta, A., editors, _Advances in Neural Information Processing Systems 23_ , pages 2334–2342. The MIT Press, Cambridge. 

- Wei, Z., Huang, J., and Hui, Y. (2011). Adaptive-beamforming-based multiple targets signal separation. In _Signal Processing, Communications and Computing (ICSPCC), 2011 IEEE International Conference on_ , pages 1–4. IEEE. 

- Yao, J., Kammoun, A., and Najim, J. (2012). Estimation of the covariance matrix of large dimensional data. Preprint arXiv:1201.4672. 

**==> picture [48 x 45] intentionally omitted <==**

**==> picture [38 x 44] intentionally omitted <==**

**==> picture [46 x 39] intentionally omitted <==**

**==> picture [12 x 8] intentionally omitted <==**

**----- Start of picture text -----**<br>
35<br>**----- End of picture text -----**<br>


## **A Mathematical Proofs** 

**Lemma A.1.** _Let {Gn} and G be c.d.f.’s on the real line and assume that there exists a compact interval that contains the support of G as well as the support of Gn for all n large enough. For_ 0 _< α <_ 1 _, let G[−] n_[1][(] _[α]_[)] _[denote][an][α][quantile][of][G][n][and][let][G][−]_[1][(] _[α]_[)] _[denote][an][α][quantile] of G. Let {Kn} be a sequence of integers with Kn →∞; further, let tn,k[..]_ = ( _k −_ 0 _._ 5) _/Kn_ ( _k_ = 1 _, . . . , Kn_ ) _._ 

_Then Gn ⇒ G if and only if_ 

**==> picture [308 x 33] intentionally omitted <==**

Proof. First, since there exists a compact interval that contains the support of _G_ as well as the support of _Gn_ for all _n_ large enough, weak convergence of _Gn_ to _G_ implies that also the second moment of _Gn_ converges to the second moment of _G_ . 

Second, we claim that, under the given set of assumptions, the convergence (A.1) is equivalent to the convergence 

**==> picture [289 x 27] intentionally omitted <==**

If this claim is true, the proof of the lemma then follows from Lemmas 8.2 and 8.3(a) of Bickel and Freedman (1981). We are, therefore, left to show the claim that the convergence (A.1) is equivalent to the convergence (A.2). 

We begin by showing that the convergence (A.1) implies the convergence (A.2). One can make the following decomposition: 

**==> picture [272 x 91] intentionally omitted <==**

Let _C_ denote the length of the compact interval that contains the support of _G_ and _Gn_ (for all _n_ large enough). Also, note that _tn,_ 1 _−_ 0 = 1 _−tn,Kn_ = 0 _._ 5 _/Kn_ . Then, for all _n_ large enough, we can use the trivial bound 

**==> picture [388 x 30] intentionally omitted <==**

Combining this bound with the previous decomposition results in 

**==> picture [323 x 109] intentionally omitted <==**

and we are left to show that 

For any _k_ = 1 _, . . . , Kn −_ 1, noting that _tn,k_ +1 _− tn,k_ = 1 _/Kn_ , 

**==> picture [418 x 61] intentionally omitted <==**

where the last inequality follows from the fact that both _G[−] n_[1] and _G[−]_[1] are (weakly) increasing functions. As a result, 

**==> picture [436 x 356] intentionally omitted <==**

The term on the right-hand side (A.5) converges to zero by assumption. The term (A.7) converges to zero because 

**==> picture [156 x 33] intentionally omitted <==**

Since both the term on the right-hand side of (A.5) and the term (A.7) converge to zero, the term (A.6) converges to zero as well by the Cauchy-Schwarz inequality. Consequently, the term (A.3) converges to zero. 

By a completely analogous argument, the term (A.4) converges to zero too. 

37 

We have thus established that the convergence (A.1) implies the convergence (A.2). By a similar argument, one can establish the reverse fact that the convergence (A.2) implies the convergence (A.1). 

It is useful to discuss Lemma A.1 a bit further. For two c.d.f.’s _G_ 1 and _G_ 2 on the real line, define 

**==> picture [365 x 44] intentionally omitted <==**

Two results are noted. 

**==> picture [52 x 46] intentionally omitted <==**

**----- Start of picture text -----**<br>
as<br>**----- End of picture text -----**<br>


First, the left-hand expression of equation (A.1) can be written as 

**==> picture [52 x 15] intentionally omitted <==**

when _p_ = _Kn_ . Since _p →∞_ , Lemma A.1 states that, under the given set of assumptions, 

**==> picture [317 x 15] intentionally omitted <==**

Second, a triangular inequality holds in the sense that for three c.d.f.’s _G_ 1 _, G_ 2, and _G_ 3 on the real line, 

**==> picture [318 x 12] intentionally omitted <==**

This second fact follows since, for example, _[√] p · ||G_ 1 _− G_ 2 _||p_ is the Euclidian distance between the two vectors ( _G[−]_ 1[1][(0] _[.]_[5] _[/p]_[)] _[, . . . , G][−]_ 1[1][((] _[p][ −]_[0] _[.]_[5)] _[/p]_[))] _[′]_[and][(] _[G][−]_ 2[1][(0] _[.]_[5] _[/p]_[)] _[, . . . , G][−]_ 2[1][((] _[p][ −]_[0] _[.]_[5)] _[/p]_[))] _[′]_[.] These two results are summarized in the following corollary. 

## **Corollary A.1.** 

_(i) Let {Gn} and G be c.d.f.’s on the real line and assume that there exists a compact interval that contains the support of G as well as the support of Gn for all n large enough. For_ 0 _< α <_ 1 _, let G[−] n_[1][(] _[α]_[)] _[denote][an][α][quantile][of][G][n][and][let][G][−]_[1][(] _[α]_[)] _[denote][an][α][quantile] of G. Also assume that p →∞._ 

_Then Gn ⇒ G if and only if_ 

**==> picture [81 x 15] intentionally omitted <==**

_where || · ||p is defined as in_ (A.8) _._ 

_(ii) Let G_ 1 _, G_ 2 _, and G_ 3 _be c.d.f.’s on the real line. Then_ 

**==> picture [201 x 12] intentionally omitted <==**

**==> picture [436 x 85] intentionally omitted <==**

38 

recalling that _λn,i_ is a ( _i −_ 0 _._ 5) _/p_ quantile of _Fn_ ; see Remark 2.1. The additional fact that 

**==> picture [317 x 31] intentionally omitted <==**

follows from the Marˇcenko-Pastur equation (2.5), Lemma A.2 of Ledoit and Wolf (2012), Assumption (A3), the definition of _qn,p[i]_[(] _**[τ]**[ n]_[), and Corollary A.1(i) again.][The convergences (A.11)] and (A.12) together with the triangular inequality for the Euclidian distance in R _[p]_ then imply that 

**==> picture [144 x 31] intentionally omitted <==**

which is the statement to be proven. 

**==> picture [52 x 46] intentionally omitted <==**

Proof of Theorem 2.2. For any probability measure _H_[�] on the nonnegative real line � and for any _c >_ 0, let _FH,_ � � _c_[denote][the][c.d.f.][on][the][real][line][induced][by][the][corresponding] solution of the Marˇcenko-Pastur equation (2.5). More specifically, for each _z ∈_ C[+] , _mFH,_ � _c_ �[(] _[z]_[)] is the unique solution for _m ∈_ C[+] to the equation 

**==> picture [182 x 27] intentionally omitted <==**

In this notation, _F_ = _FH,c_ . 

Recall that _Fn_ denotes the empirical c.d.f. of the sample eigenvalues _**λ** n_ . Furthermore, for **t**[..] = ( _t_ 1 _, . . . , tp_ ) _[′] ∈_ [0 _, ∞_ ) _[p]_ , denote by _H_[�] **t** the probability distribution that places mass 1 _/p_ at each of the _ti_ ( _i_ = 1 _, . . . , p_ ). The objective function in equation (2.19) can then be re-expressed as 

**==> picture [78 x 16] intentionally omitted <==**

where _|| · ||p_ is defined as in (A.8). Note here that _FH_ � **t** _,_ � _cn_[is][nothing][else][than] _[F] n,p_ **[ t]**[of][equa-] tion (2.15); but for the purposes of this proof, the notation _FH_ � **t** _,_ � _cn_[is][more][convenient.] Consider the following infeasible estimator of the limiting spectral distribution _H_ : 

**==> picture [290 x 23] intentionally omitted <==**

where the minimization is over _all_ probability measures _H_[�] on the real line; the estimator _H n_ is infeasible, since one cannot minimize over all probability measures on the real line in practice. By definition, 

**==> picture [298 x 14] intentionally omitted <==**

Therefore, 

**==> picture [410 x 102] intentionally omitted <==**

39 

In the case _c <_ 1, combining Corollary A.1(i) with Lemma A.2 of Ledoit and Wolf (2012) shows that _A →_ 0 almost surely. In the case _c >_ 1, one can also show that _A →_ 0 almost surely: Lemma A.2 of Ledoit and Wolf (2012) implies that _F_ ~~_H_~~ _,_ � _cn[⇒][F]_ almost surely; then � use equation (2.7) together with the fact that _cn → c_ to deduce that also _FH,_ � _cn ⇒ F_ almost surely; finally apply Corollary A.1(i). Combining Corollary A.1(i) with the fact that _Fn ⇒ F_ almost surely (Silverstein, 1995) shows that _B →_ 0 almost surely in addition to _A →_ 0 almost surely. Therefore, _||_ ~~_F_~~ _H n,_ � _cn[−][F][||][p][→]_[0][almost][surely.][Using][Corollary][A.1(i)][again][shows][that] ~~_F_~~ �[almost][surely.] _H n,cn[⇒][F]_ 

A feasible estimator of _H_ is given by 

**==> picture [136 x 24] intentionally omitted <==**

**==> picture [52 x 46] intentionally omitted <==**

instead of by (A.13), where the subset _Pn_ denotes the set of probability measures that are equal-weighted mixtures of _p_ point masses on the nonnegative real line: 

**==> picture [336 x 31] intentionally omitted <==**

The fact that the minimization over a but dense family of probability measures, instead of all probability measures on the nonnegative real line, does not affect the strong consistency of the estimator of _F_ follows by arguments similar to those used in the proof of Corollary 5.1(i) of Ledoit and Wolf (2012). Therefore, it also holds that _FH_ � _n,_ � _cn[⇒][F]_[almost][surely.] 

surely;Havingsee establishedthe proof ofthatTheorem _FH_ � _n,_ � _cn_ 5.1(ii) _[⇒][F]_ of[almost] Ledoit[surely,] and Wolf[it][follows] (2012).[that] Since[also] _H[H]_[�][�] _n[n]_ is _[⇒]_ recognized _[H]_[almost] � � as the empirical distribution (function) of the _τn,i_ ( _i_ = 1 _, . . . , p_ ), _τn,i_ is a ( _i −_ 0 _._ 5) _/p_ quantile of _H_[�] _n_ ; see Remark 2.1. Therefore, it follows from Corollary A.1(i) that 

The additional fact that 

**==> picture [308 x 93] intentionally omitted <==**

follows directly from Assumption (A3) and Corollary A.1(i) again. The convergences (A.15) and (A.16) together with the triangular inequality for the Euclidian distance in R _[p]_ then imply that 

**==> picture [117 x 31] intentionally omitted <==**

which is the statement to be proven. 

Proof of Theorem 3.1. The claim for the case _p < n_ follows immediately from Proposition 4.3(ii) of Ledoit and Wolf (2012). 

40 

To treat the case _p > n_ , let _j_ denote the smallest integer _i_ for which _λi >_ 0. Note that ( _j −_ 1) _/p →_ ( _c −_ 1) _/c_ almost surely by the results of Bai and Silverstein (1999); indeed, since the _λi_ are sorted in increasing order, ( _j −_ 1) _/p_ is just the fraction of sample eigenvalues that are equal to zero. 

Now restrict attention to the set of probability one on which _m_[�] ˘ _F_ (0) _→ m_ ˘ _F_ (0), _H_[�] _n ⇒ H_ , and ( _j −_ 1) _/p →_ ( _c −_ 1) _/c_ . Applying Proposition 4.3(i)(a) of Ledoit and Wolf (2012) to _F_ , it ˘ can be shown that _mH_ � _n,_ � _cn_[(] _[λ]_[)] _[→][m]_[˘] _[F]_[ (] _[λ]_[)][uniformly][in] _[λ][∈]_[Supp][(] _[F]_ ), except for two arbitrarily small regions at the lower and upper end of Supp( _F_ ). We can write 

**==> picture [401 x 84] intentionally omitted <==**

The fact that the summand _D_ 1 converges to zero is obvious, keeping in mind that _c >_ 1 and _m_ ˘ _F_ (0) _>_ 0. The fact that the summand _D_ 2 converges to zero follows by arguments similar to those in the proof of Proposition 4.3(i)(b) of Ledoit and Wolf (2012). 

We have thus shown that there exists a set of probability one on which _||S_[�] _n − Sn[or][||][F][→]_[0.] 

## **B of Remark 4.1** 

Notation. 

**==> picture [46 x 39] intentionally omitted <==**

- Let _y_ be a real _p_ -dimensional random vector with covariance matrix Σ. 

- Let _Ik_ denote the _k_ -dimensional identity matrix, where 1 _≤ k ≤ p_ . 

- Let _W_ be a real nonrandom matrix of dimension _p × k_ such that _W[′] W_ = _Ik_ . 

- Let _wi_ denote the _i_ th column vector of _W_ ( _i_ = 1 _, . . . , k_ ). 

We start from the following two statements. 

- (1) If Cov[ _wi[′][y, w] j[′][y]_[]][=][0][for][all] _[i]_[=] _[j]_[then][the][variation][attributable][to][the][set][of][random] variables ( _w_ 1 _[′][y, . . . , w] k[′][y]_[)][is][�] _[k] i_ =1[Var][[] _[w] i[′][y]_[].] 

- 

- (2) If _R_ is a _k × k_ rotation matrix, that is, _R[′] R_ = _RR[′]_ = _Ik_ , and _wi_ is the _i_ th column vector of the matrix _WR_ , then the variation attributable to the rotated variables ( � _w_ 1 _[′][y, . . . ,][w]_[�] _k[′][y]_[)] is the same as the variation attributable to the original variables ( _w_ 1 _[′][y, . . . , w] k[′][y]_[).] 

Together, Statements (1) and (2) imply that, even if Cov[ _wi[′][y, w] j[′][y]_[]] _[ ̸]_[= 0][for] _[i][ ̸]_[=] _[ j]_[,][the][variation] attributable to ( _w_ 1 _[′][y, . . . , w] k[′][y]_[)][is][still][�] _[k] i_ =1[Var][[] _[w] i[′][y]_[].] 

Proof. Let us choose _R_ as a matrix of eigenvectors of _W[′]_ Σ _W_ . Then ( _WR_ ) _[′]_ Σ( _WR_ ) is diagonal and ( _WR_ ) _[′]_ ( _WR_ ) = _Ik_ . Therefore, by Statement (1), the variation attributable to ( � _w_ 1 _[′][y, . . . ,][w]_[�] _k[′][y]_[)][is][�] _[k] i_ =1[Var][[][ �] _[w] i[′][y]_[] =][ Tr][[(] _[WR][′]_[)Σ(] _[WR]_[)].][By][the][properties][of][the][trace][operator,] this is equal to Tr( _W[′]_ Σ _W_ ) =[�] _[k] i_ =1[Var][[] _[w] i[′][y]_[].][By][Statement][(2),][it][is][the][same][as][the][variation] attributable to ( _w_ 1 _[′][y, . . . , w] k[′][y]_[).] 

41 

