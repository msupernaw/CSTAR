\name{recruitment}
\alias{recruitment}
\alias{constant_recruitment}
\alias{beverton_holt}
\alias{beverton_holt_steepness}
\alias{ricker}
\alias{ricker_equilibrium}
\alias{ricker_steepness}
\alias{beverton_holt_dep}
\alias{shepherd}
\alias{deriso}
\title{Deterministic stock--recruitment relationships}
\description{Nine independently implemented scalar recruitment models. Scientific specification 0.3.0. No stochastic deviations or bias corrections are applied.}
\usage{
constant_recruitment(r0)
beverton_holt(alpha, beta, spawning)
beverton_holt_steepness(r0, phi0, h, spawning)
ricker(alpha, beta, spawning)
ricker_equilibrium(r0, phi0, productivity, spawning)
ricker_steepness(r0, phi0, h, spawning)
beverton_holt_dep(alpha, beta, exponent, spawning)
shepherd(alpha, beta, exponent, spawning)
deriso(alpha, beta, shape, spawning)
}
\arguments{
\item{r0}{Unfished equilibrium recruitment, positive in equilibrium forms; nonnegative in constant_recruitment.}
\item{phi0}{Positive unfished spawning stock per recruit. The product r0*phi0 must be finite, positive and representable.}
\item{h}{Steepness: recruitment at 20 percent of unfished spawning stock divided by r0. Require 0.2 <= h < 1 for Beverton--Holt or h >= 0.2 for Ricker.}
\item{spawning}{Nonnegative spawning biomass, spawning abundance or egg production, with consistent units.}
\item{alpha}{Positive maximum recruitment for Beverton--Holt variants; positive low-stock productivity for Ricker, Shepherd and Deriso.}
\item{beta}{Positive half-maximum stock for Beverton--Holt, or that stock raised to exponent for the powered variant. Positive stock scale for Shepherd. Nonnegative inverse stock scale for Ricker and Deriso.}
\item{productivity}{Nonnegative dimensionless log compensation ratio A in equilibrium Ricker.}
\item{exponent}{Power c, at least one for beverton_holt_dep and positive for Shepherd.}
\item{shape}{Real Deriso shape c; positive values require beta*c*spawning <= 1. Zero is the Ricker limit.}
}
\details{
Standard Beverton--Holt is alpha*S/(beta+S). Its steepness form is
4*r0*h*S/((1-h)*r0*phi0+(5*h-1)*S). The h=0.2 linear limiting form is supported; h=1 is excluded.

Ricker is alpha*S*exp(-beta*S). Equilibrium Ricker is
(S/phi0)*exp(A*(1-S/(r0*phi0))). Steepness Ricker sets A=log(5*h)/0.8 and permits h greater than one.

Powered Beverton--Holt is alpha*S^c/(beta+S^c), with c>=1. Beta has stock^c units; half-maximum stock is beta^(1/c). Shepherd is alpha*S/(1+(S/beta)^c).

Deriso--Schnute is alpha*S*(1-beta*c*S)^(1/c), with the c=0 Ricker limit defined explicitly. For positive c, equality at the cutoff returns zero, and a negative base raises an error. At c=-1 and positive beta it reduces to a Beverton--Holt curve.

All model inputs must be finite real scalars. Invalid domains and result overflow raise errors, even at zero spawning; numerical underflow to zero is allowed. No implicit recycling occurs. The caller defines spawning units, recruitment age and time lag. Scientific review remains pending; see specs/recruitment.md in the repository for the complete contract and sources.
}
\value{A nonnegative double-precision scalar giving recruitment.}
\examples{
constant_recruitment(100)
beverton_holt(100, 50, 50)
beverton_holt_steepness(100, 5, 0.75, 100)
ricker_steepness(100, 5, 0.75, 100)
deriso(2, 0.1, 0, 10)
}
