#!/usr/bin/env python3
from pathlib import Path
from fractions import Fraction as F
import json
D=Path(__file__).resolve().parent
x=json.load(open(D/'R70_STATIC_GAUSSIAN_TAIL_CERTIFICATE.json'))
def f(q):return float(F(q))
rows='\n'.join(f"{r['m']} & {f(r['P']):.6f} & {f(r['Q']):.6f} \\\\" for r in x['rows'])
s=r'''\documentclass[10pt,a4paper]{article}
\usepackage[margin=19mm]{geometry}
\usepackage[T1]{fontenc}
\usepackage{lmodern,microtype,amsmath,amssymb,amsthm,booktabs,array,hyperref}
\hypersetup{colorlinks=true,linkcolor=blue}
\setlength{\parskip}{4pt}
\newtheorem{theorem}{Theorem}
\newtheorem{lemma}{Lemma}
\newtheorem{corollary}{Corollary}
\title{\bfseries Q-LENS: Certified All-Mode Static Green-Tail Elimination\\for the Original Curved Maxwell Cylinder}
\author{Han Jae Jun\\Chungnam National University (CNU)}
\date{5 November 2026 (KST)}
\begin{document}
\maketitle
\begin{abstract}
A new exact certificate removes the static singular-Green \emph{tail} for all 27 stored Fourier modes in the actual cylindrical geometry. A Gaussian splitting of the Coulomb kernel provides operator-norm estimates without isolating observer-centred balls, including a derivative bound for the volume-charge channel. Exact dyadic Bernstein arithmetic on the stored three-component bicubic splines gives all-mode bounds on the polarization and its divergence. With Gaussian truncation parameter $T=10^{12}\,\mathrm{m}^{-1}$, the combined static volume-tail error is smaller than $2.220\times10^{-9}\,\mathrm{V/m}$ everywhere, and the static boundary-charge tail on points at least $10\,\mathrm{nm}$ from the physical cylinder boundary is smaller than $7.489\times10^{-43}\,\mathrm{V/m}$. These are \emph{analytic truncation certificates}, not error bounds on the existing six-point quadrature or on the actual residual of the computed Maxwell solution. The finite-$T$ smooth integrals, the surface boundary layer and the dynamic Helmholtz remainder remain unverified.
\end{abstract}
\section{Operator, physical geometry and decomposition}
Let $a=1/40\,\mathrm m$, $L=1/100\,\mathrm m$, $D=\{0\le r<a,\ |z|<L/2\}\subset\mathbb R^3$. The physical susceptibility and outgoing kernel are
\begin{equation}
 \chi(r)=-\frac{\tfrac12(r/a)^2}{1+0.03i},\qquad
 k=\frac{2\pi(30\times10^9)}{299792458}<630\,\mathrm{m}^{-1},\qquad
 G_k(R)=\frac{e^{ikR}}{4\pi R}.
\end{equation}
The distributionally exact charge representation, for $P=\chi E$ extended by zero, is
\begin{equation}\label{eq:V}
 {\cal V}P=k^2G_k*(\mathbf1_D P)+\nabla G_k*(\mathbf1_D q)-\nabla G_k*(\sigma\delta_{\partial D}),\quad q=\nabla\!\cdot P,\quad\sigma=P\cdot n.
\end{equation}
The smooth-but-possibly-nonanalytic dynamic correction $H_k(R):=(e^{ikR}-1)/(4\pi R)$ is kept \emph{unchanged} in $G_k=G_0+H_k$; this paper certifies the singular static $G_0(R)=1/(4\pi R)$ part only.
For arbitrary $T>0$ define the Gaussian-regularized kernel and its tail,
\begin{align}\label{eq:split}
 G_{0,T}(R)&=\frac{\operatorname{erf}(TR)}{4\pi R}
  =\frac1{2\pi^{3/2}}\int_0^T e^{-t^2R^2}\,dt,\\
 R_T(R)&=G_0(R)-G_{0,T}(R)=\frac{\operatorname{erfc}(TR)}{4\pi R}.
\end{align}
The apparent origin singularity of $G_{0,T}$ is removable. In fact $G_{0,T}(0)=T/(2\pi^{3/2})$ and $G_{0,T}$ is smooth in Cartesian coordinates because its exponential integrand is entire.
\begin{lemma}[Exact three-dimensional tail norms]\label{lem:l1}
For every $T>0$,
\begin{equation}\label{eq:l1}
 \|R_T\|_{L^1(\mathbb R^3)}=\frac1{4T^2},\qquad
 \|\nabla R_T\|_{L^1(\mathbb R^3)}=\frac{2}{\sqrt\pi T}.
\end{equation}
Consequently, for bounded (possibly vector-valued, complex) compactly supported fields $P,q$,
\begin{equation}\label{eq:young}
 \|k^2R_T*P\|_\infty\le \frac{k^2\|P\|_\infty}{4T^2},\qquad
 \|\nabla R_T*q\|_\infty\le\frac{2\|q\|_\infty}{\sqrt\pi T}.
\end{equation}
\end{lemma}
\begin{proof}
Using $d^3x=4\pi R^2dR$,
\[
 \int_{\mathbb R^3}R_T\,d^3x=\int_0^\infty R\,\operatorname{erfc}(TR)\,dR=\frac1{4T^2}.
\]
Since $R_T$ is positive and radial decreasing,
\begin{align*}
\int_{\mathbb R^3}|\nabla R_T|\,d^3x
 &=\int_0^\infty\left[\operatorname{erfc}(TR)+\frac{2TR}{\sqrt\pi}e^{-T^2R^2}\right]dR
 =\frac2{\sqrt\pi T}.
\end{align*}
The integrals are elementary Gaussian integrals and Young's convolution inequality yields~\eqref{eq:young}. The estimates hold for \emph{every observation point}, including the cylinder boundary, for these \emph{volume} convolutions.
\end{proof}
\section{Exact dyadic bounds for the executed 27-mode trial field}
Take the actual R67 least-squares saved coefficients $E_{m,j}(r_i,z_j)$, $m=0,1,\ldots,13$, and the saved R69 IEEE-754 cardinal cubic coefficients in $r,z$. Their exact dyadic values define on each of the 99 knot subrectangles a tensor bicubic polynomial. Extend to negative $m$ by the saved reflection symmetry, whose component magnitudes are unchanged. For a bicubic polynomial in Bernstein form $E=\sum_{i,j=0}^3 b_{ij}B_i^3(s)B_j^3(t)$, the convex-hull property and the exact derivative formulas give
\begin{equation}\label{eq:bern}
 \sup |E|\le\max_{i,j}(|\Re b_{ij}|+|\Im b_{ij}|),\quad
 \sup|\partial_r E|\le\max_{i<3,j}\frac{3(|\Re(b_{i+1,j}-b_{ij})|+|\Im(b_{i+1,j}-b_{ij})|)}{\Delta r},
\end{equation}
with the analogous $z$-derivative formula. The code interprets \emph{each} stored binary64 coefficient as an exact dyadic rational; it performs all conversions, maximizations and derivative bounds in exact \texttt{Fraction} arithmetic, rounding \emph{up} to a $10^{-9}$ grid only after the rational maximum is determined.
Writing $U_{r,m},U_{\phi,m},U_{z,m},D_{r,m},D_{z,m}$ for these certified upper bounds, the exact cylindrical divergence is
\begin{equation}\label{eq:q}
 q_m=\left(\chi'+\frac\chi r\right)E_{r,m}+\chi\partial_r E_{r,m}
 +\frac{im\chi}{r}E_{\phi,m}+\chi\partial_z E_{z,m}.
\end{equation}
Since $|\chi|\le800r^2$, $|\chi'|\le1600r$, and $r\le a=1/40$,
\begin{align}\label{eq:permode}
 P_m^{\mathrm{bd}}&:=\tfrac12(U_{r,m}+U_{\phi,m}+U_{z,m}),\\
 Q_m^{\mathrm{bd}}&:=20\left(3U_{r,m}+aD_{r,m}+|m|U_{\phi,m}+aD_{z,m}\right).
\end{align}
The two terms are bounds on $\|P_m\|_\infty$ and $\|q_m\|_\infty$, respectively. For the full 27-mode sum set $P_\Sigma=P_0^{\mathrm{bd}}+2\sum_{m=1}^{13}P_m^{\mathrm{bd}}$ and similarly for $Q_\Sigma$. Their exact rational certified values are
\begin{equation}\label{eq:cert}
 \boxed{P_\Sigma=7.1621418305,\qquad Q_\Sigma=1849.640628726.}
\end{equation}
The individual mode bounds below are \emph{displayed after rounding}; the exact dyadic/decimal-rational certificate is included separately.
\begin{center}\small
\begin{tabular}{r r r}
\toprule $m\ge0$ & $P_m^{\mathrm{bd}}$ (V/m equivalent polarization) & $Q_m^{\mathrm{bd}}$ (V/m$^2$)\\\midrule
__ROWS__
\bottomrule
\end{tabular}
\end{center}
Here the \emph{polarization} bound carries the units of electric field because $\chi$ is dimensionless. The Gaussian auxiliary parameter $T$ is not a physical wave number or required physical mesh size.
\section{Global volume-tail theorem and strict-interior surface certificate}
\begin{theorem}[The executed all-27-mode static truncation certificate]\label{thm:main}
For the frozen spline fields just specified and $T=10^{12}\,\mathrm{m}^{-1}$, the exact static Maxwell \emph{volume} tail obeys, at every observation point in $\mathbb R^3$,
\begin{equation}\label{eq:totalv}
 \left\| k^2R_T*(\mathbf1_D P)+\nabla R_T*(\mathbf1_D q)\right\|_\infty
 \le\frac{630^2P_\Sigma}{4T^2}+\frac{6Q_\Sigma}{5T}
 < \boxed{2.220\times10^{-9}\;\mathrm{V/m}}.
\end{equation}
Furthermore, if $D_d=\{x\in D:\operatorname{dist}(x,\partial D)\ge d\}$ with $d=10^{-8}\,\mathrm m$, the neglected static \emph{surface} tail from both the cylindrical wall and the two planar ends obeys
\begin{equation}\label{eq:surftail}
 \left\|\nabla R_T*(\sigma\delta_{\partial D})\right\|_{L^\infty(D_d)}
 <\boxed{7.489\times10^{-43}\;\mathrm{V/m}}.
\end{equation}
Hence the combined static part of~\eqref{eq:V}, restricted to $D_d$, has truncation error less than $2.220\times10^{-9}\,\mathrm{V/m}$.
\end{theorem}
\begin{proof}
Apply~\eqref{eq:young} to the bounds in~\eqref{eq:cert}; use $k<630$ and $1/\sqrt\pi<3/5$. The two exact rational contributions are $7.106635231313625\times10^{-19}$ and $2.2195687544712\times10^{-9}\,\mathrm{V/m}$, respectively.

For surface charge, $\|\sigma\|_\infty\le\sigma_\Sigma$ where the dyadic certificate gives $\sigma_\Sigma=3.5373123545$ and the physical boundary area is $S=2\pi a(L+a)$. At any source/observation separation $R\ge d$,
\begin{equation}\label{eq:gradtail}
 |\nabla R_T(R)|\le\frac1{4\pi}\left[\frac{\operatorname{erfc}(Td)}{d^2}+\frac{2T}{\sqrt\pi d}e^{-(Td)^2}\right].
\end{equation}
Here $Td=10^4$. Using $\operatorname{erfc}(u)\le e^{-u^2}$ for $u\ge1$, $2/\sqrt\pi<6/5$ and $e^{-v}\le8!/v^8$ for $v=(Td)^2=10^8$,
\begin{equation}\label{eq:surfrat}
 \|\nabla R_T*(\sigma\delta_{\partial D})\|_{L^\infty(D_d)}
 \le\frac{a(L+a)}2\sigma_\Sigma
 \frac{8!}{(T^2d^2)^8}\left(\frac1{d^2}+\frac{6T}{5d}\right)
 <7.489\times10^{-43}.
\end{equation}
All final comparisons are exact rational inequalities; no floating-point exponentials or Bessel functions are required to verify them.
\end{proof}
\begin{corollary}[Normalized weighted restricted $L^2$]
Let $w(r)=(\beta/\delta)(r/a)^2$, $\beta=1/2$, $\delta=0.03$, and $C=\pi a^2L\beta/(2\delta)$ as in R67. Since $\int_D w(x)\,dV=C$, the theorem's uniform bound also implies a normalized weighted $L^2$ error on $D_d$ strictly below $2.220\times10^{-9}\,\mathrm{V/m}$. This \emph{does not} bound the residual on the excluded boundary layer $D\setminus D_d$.
\end{corollary}
\section{Finite smooth-integral representation and remaining exact handoffs}
The finite-$T$ static \emph{azimuthal} $m=0$ channel can be reduced exactly to the nonsingular Bessel integral
\begin{equation}\label{eq:i1}
 \mathcal V_{0,T}^{(s)}(r,z)=\frac{k^2}{\sqrt\pi}\int_0^T\!dt\int_{-L/2}^{L/2}\!dz'\int_0^a\!r'dr'\, P_{\phi,0}(r',z')
 e^{-t^2[r^2+(r')^2+(z-z')^2]} I_1(2t^2rr').
\end{equation}
It follows from $\int_0^{2\pi}\cos\theta\,e^{\xi\cos\theta}d\theta=2\pi I_1(\xi)$. In numerical work, evaluate $e^{-t^2[(r-r')^2+(z-z')^2]}I_{1e}(2t^2rr')$ using a \emph{scaled} modified Bessel function to prevent overflow/underflow. Higher Fourier modes involve $I_m$ and $I_{m\pm1}$ in the static volume and surface kernels. Thus the angular integration of the \emph{regularized static} kernel is exact; it is not a certified execution of the remaining $(t,r',z')$ integrals.

The R69/R68 discrete no-go theorem ($\inf_u\|M_q u-f\|_2>5\times10^{-4}\,\mathrm{V/m}$ for the frozen quadrature matrix) remains unchanged. The present bound measures the error between an \emph{exact static singular convolution} and a \emph{new regularized static convolution}, not the discrepancy between the original six-point source quadrature and the continuum operator. It therefore neither nullifies the R68 discrete obstruction nor establishes the full computed-field residual.

\paragraph{Exact remaining gaps.}
(1) Evaluate the finite-$T$ regularized static volume/surface integrals with \emph{executed outward interval} bounds; (2) bound the static surface contribution on $D\setminus D_d$ in the global weighted $L^2$ norm; (3) evaluate the dynamic $H_k$ volume, charge and surface convolutions with certified error; (4) compare the resulting continuum residual of the 27-mode trial field with $10^{-5}\,\mathrm{V/m}$; and (5) preserve R68's distinction between sampled and continuum residuals. \textbf{No closure of those claims is asserted.}

\paragraph{Reproduction.}
The file \texttt{r70\_global\_gaussian\_certificate.py} reads the frozen R67 LS arrays and R69 splines, certifies all modal values and derivatives using rational Bernstein arithmetic, and emits \texttt{R70\_STATIC\_GAUSSIAN\_TAIL\_CERTIFICATE.json} with source SHA-256 checksums and the exact rational results. All rational comparisons can be replayed without SciPy, floating-point integration, or the original Maxwell quadrature.
\end{document}
'''
s=s.replace('__ROWS__',rows)
(D/'QLENS_R70_GAUSSIAN_STATIC_TAIL_PROOFS_EN.tex').write_text(s)
print('wrote',D/'QLENS_R70_GAUSSIAN_STATIC_TAIL_PROOFS_EN.tex',len(s),'bytes')
