<a id="chap:remo"></a>

# The REMO Model

Throughout this study new methodical developments will be implemented and validated with the regional hydrostatic climate model REMO REMO. In this chapter a brief overview of the REMO model in general and its dynamical core in particular is given.

<a id="sec:remo_overview"></a>

## Overview

REMO [@Jacob2001] (bibliography entry needed: Jacob2001b) is a three-dimensional hydrostatic primitive equation regional climate model originally based on the German Weather Service “Europa-Modell” [@Majewski1991]. To allow application to climate projections the physics package of the Max Planck Institute for Meteorology global climate model ECHAM4 [@Roeckner1996] was implemented into REMO and has since been continuously developed and expanded. More recently the model has also been updated with a non-hydrostatic extension (bibliography entry needed: Goettel2008).

<a id="subsec:remo_physics"></a>

### Physics

The present work will exclusively deal with the dynamical component of the model, i.e., the solution of the primitive equations in Euler-form and more specifically the computation of the pressure gradient force. Giving even a cursory overview of the numerous physical parameterizations in REMO, i.e., those parts of the model that describe diabatic processes such as, e.g., freezing and melting, microphysical interactions, radiative transfer and other components of the climate not covered by the primitive equations, is hence beyond the scope of this work. Instead some of the main parameterization schemes are listed and appropriate references are pointed out for detailed descriptions. The main characteristics of the physical parameterizations are given by a radiation scheme based on [@Morcrette1986] and [@Giorgetta1995]. The treatment of stratiform clouds is governed by schemes based on [@Sundqvist1978] with modifications based on [@Roeckner1996], where also a lot of in-depth information on several other parameterizations in REMO can be found. Cumulus convection is represented through a mass flux scheme after [@Tiedtke1989] and [@Nordeng1994]. The turbulent surface fluxes are computed according to Monin-Obukhov similarity theory [@Louis1979] with vertical diffusion based on the turbulent kinetic energy. Soil processes are modeled with a 5-layer diffusion scheme for heat transfer and a bucket approach for soil moisture, interception by vegetation and snow with modifications that allow the freezing and thawing of soil water [@Semmler2002]. The runoff scheme is based on [@Duemenil1992].

<a id="subsec:remo_dynamics"></a>

### Dynamics

The most important aspects of REMO’s dynamical core will be covered in the following sections in some detail, but here the main features as relevant for the developments in later chapters are summarized. The basic model formulation is based on the hydrostatic primitive equation system (bibliography entry needed: White2005)), i.e., a rendition of the Euler-equations of motion under the assumption of a hydrostatically balanced atmosphere. In such cases the third equation of motion reduces to a diagnostic relationship for the geopotential height, significantly reducing computational costs in the process, but also limiting the model to coarser resolutions beyond about ten kilometers.

The basic equations are discretized using a centered finite-difference approach on a regular longitude-latitude grid in the horizontal and a hybrid terrain-following grid in the vertical. For the time discretization the leapfrog scheme is employed, necessitating the use of a filter to maintain stability of the computation. In REMO the Asselin-filter is used for this purpose. While centered differences in general would allow for second order approximations, in practice the use of the Asselin-filter limits the order of approximation somewhat below this mark (bibliography entry needed: Duran2010).

Stability requirements also motivate the addition of diffusion terms to the equations in order to prevent the accumulation of numerical noise at the shortest wavelengths resolved by the model. To lessen the constraints given by the CFL number (bibliography entry needed: Duran2010), some of the model also features implicit formulations. On the one hand the vertical advection is handled by the classical Crank-Nicolson scheme. On the other hand processes prone to generating gravity waves are dealt with applying the scheme of [@Simmons1981] but can also be approached explicitly instead, depending on model configuration. Implicit formulations enable the use of larger timesteps, generally outweighing the drawbacks of having to solve additional equations in each of them.

Furthermore, since REMO is a regional model boundary conditions need to be provided in addition to an initial state, generally created from global model output or reanalysis products. To smoothly impose the boundary values on the solution a lateral relaxation scheme after [@Davies1976] is applied.

<a id="sec:remo_prelim"></a>

## Coordinate Systems

In this section the coordinate systems used in REMO are described as a prerequisite to formulating the equations of motions later on.

<a id="subsec:horiz_coord_system"></a>

### Horizontal Coordinate System

REMO employs a spherical coordinate system in the horizontal directions. It is derived by intricate rotation of the standard geographical coordinate system. The rotation is constructed such that the rotated equator passes through the center of the domain. Near the poles meridional convergence can result in very small computational cells, effectively dominating the choice of timestep for the whole domain due to the CFL-condition (bibliography entry needed: Duran2010). Because REMO is a regional model the rotation in general guarantees that the rotated domain is far away from the poles, as illustrated by [1.1](#fig:rotation). Consequently, the influence of meridional convergence on the choice of viable timesteps is strongly limited. A detailed account of the coordinate transformation, its inverse and the conversion of wind components between the rotated and the geographical system can be found in the literature (bibliography entry needed: emdm). Note however that the resulting equation systems – before and after transformation – are exactly the same with only one exception: the Coriolis factor $f = 2\Omega\sin{\varphi}$. In the rotated system one instead has:

<a id="eq:coriolis"></a>

$$
\begin{equation}
\label{eq:coriolis}
f = 2\Omega\left(\sin\varphi\sin\varphi^N + \cos\varphi\cos\varphi^N\cos\left(\lambda-\lambda^N\right)\right)
\end{equation}
$$

where $\left(\lambda, \varphi\right)$ are the rotated longitude and latitude respectively and $\left(\lambda^N, \varphi^N\right)$ are the coordinates of the geographical north pole in the rotated system.

<a id="fig:rotation"></a>

![Rotated computational grid over the geographic grid](images/rotation.png)

*Illustration of the rotated REMO domain.*

<a id="subsec:vert_coord_system"></a>

### Vertical Coordinate System

In the vertical direction the REMO model uses a terrain-following coordinate system. The classical example of such a coordinate for meteorological use is the $\sigma$-coordinate developed by [@Phillips1957]. The idea is to express the model height not in terms of, e.g., geometric or geopotential height, or in terms of the atmospheric pressure but as the ratio of hydrostatic pressure to hydrostatic surface pressure:

$$
\sigma = \frac{p}{p_s}
$$

Clearly at surface level one has $p = p_s$ and hence $\sigma = 1$. The lowest coordinate surface in the $\sigma$-system coincides with the bottom topography. On the other hand at the top of the atmosphere one has $p = 0$ and hence also $\sigma = 0$. Since the coordinate is built from the hydrostatic pressure – which of course is a monotone function of height – the result is also a monotone function, allowing its use as a vertical coordinate in the equations of motion. The main advantage is that the lower vertical boundary condition simplifies substantially, avoiding the use of, e.g., uncentred differences in the presence of sloping topography.

There are however also a number of tradeoffs: meteorological observations often are given on surfaces of constant pressure. Such data has to be interpolated to $\sigma$-surfaces to be used as driving data in terrain-following models (e.g., [@Sundqvist1976]). Additionally while the sloping of coordinate surfaces is useful at the lower boundary, it serves no purpose in the upper atmosphere. Here typical flow regimes tend to follow isobaric surfaces that would be most naturally expressed in a pressure coordinate. Consequently, the representation along $\sigma$-surfaces is often numerically more difficult and can produce noise around steeply sloped coordinate surfaces even in the upper atmosphere.

Moreover, the representation of the horizontal pressure gradient force is also more complicated in this and related coordinates [@Sundqvist1978]. To reduce these disadvantages REMO instead uses a hybrid coordinate after [@Simmons1981], which will be referred to as the $\eta$-coordinate during this work. The idea is to use a pressure coordinate in a large part of the upper atmosphere thereby facilitating a natural representation of the flow. At the lower boundary a $\sigma$-system is used instead to retain the advantages of terrain following coordinates in regards to the lower boundary condition. Between the two regimes the coordinate is linearly interpolated to allow a suitable transition.

This can be written

<a id="eq:eta"></a>

$$
\begin{equation}
\label{eq:eta}
\begin{aligned}
\eta =
\begin{cases}
\frac{p}{p_r}                                                     & \text{for}\ 0\leq p\leq p_t   \\
\frac{p-p_t}{p_s-p_t} + \frac{p_t}{p_r}\cdot\frac{p_s-p}{p_s-p_t} & \text{for}\ p_t\leq p\leq p_s
\end{cases}
\end{aligned}
\end{equation}
$$

with $p_r$ a constant reference pressure and $p_t$ a pressure threshold above which $\eta$ is identical to a pressure coordinate. In REMO $p_r = \SI{1013.25}{hPa}$ is used for the reference pressure. The pressure threshold varies between simulations but is generally chosen roughly around $\SI{220}{hPa}$. From [\[eq:eta\]](#eq:eta) it can be readily seen that one has $\eta = 1$ for $p = p_s$, i.e., the lowest coordinate surface exactly follows the given orography. As will be seen later this is enough to ensure the benefits of a simplified lower boundary condition. At $p = p_t$ the two terms in [\[eq:eta\]](#eq:eta) are exactly identical and the transition between the terrain-following and the pressure regime is continuous. Clearly, the influence of orographic variation on the coordinate surfaces is decaying linearly towards the threshold $p_t$. For any pressure $p\leq p_t$ the coordinate surfaces are indeed completely independent of the given surface elevation. In this way detrimental numerical effects of the sloping $\eta$-surfaces as discussed above are effectively limited. Furthermore, the pressure surfaces in the upper atmosphere are well suited to describe flow in the free atmosphere. [1.4](#fig:lorenz) illustrates these typical features of the coordinate surfaces in the $\eta$-system.

According to [\[eq:eta\]](#eq:eta) $\eta$ is a function of $p$ and $p_s$, but likewise one can express $p$ as a function of $\eta$ and $p_s$. With the definitions

<a id="eq:ak"></a>

$$
\begin{equation}
\label{eq:ak}
\begin{aligned}
A(\eta) =
\begin{cases}
p_r\eta                                    & \text{for}\ 0\leq\eta\leq\eta_t  \\
\frac{p_r p_t}{p_r-p_t}\left(1-\eta\right) & \text{for}\ \eta_t\leq\eta\leq 1
\end{cases}
\end{aligned}
\end{equation}
$$

<a id="eq:bk"></a>

$$
\begin{equation}
\label{eq:bk}
\begin{aligned}
B(\eta) =
\begin{cases}
0                           & \text{for}\ 0\leq\eta\leq\eta_t  \\
\frac{p_r\eta-p_t}{p_r-p_t} & \text{for}\ \eta_t\leq\eta\leq 1
\end{cases}
\end{aligned}
\end{equation}
$$

where $\eta_t$ is the $\eta$-value corresponding to the pressure threshold $p_t$, i.e., $\eta_t = \frac{p_t}{p_r}$, we can write:

<a id="eq:akbkps"></a>

$$
\begin{equation}
\label{eq:akbkps}
p = A(\eta) + B(\eta)\cdot p_s
\end{equation}
$$

This means that in the $\eta$-system the atmospheric pressure takes the form of a linear function. As will be seen later equation [\[eq:akbkps\]](#eq:akbkps) can be used as a diagnostic equation to recover the pressure from the given atmospheric parameters $A(\eta), B(\eta)$ and the hydrostatic surface pressure $p_s$.

## Continuous Model Equations

In this section the basic continuous equations of motion, used to advance the meteorological variables of interest in time, are given. This exposition closely follows (bibliography entry needed: emdm) where more in-depth information about the dynamical core can be found.

### Prognostic Equations

Here the main equations for each of the prognostic variables are formulated: hydrostatic surface pressure, horizontal wind components, temperature as well as specific humidity, cloud water and cloud ice.

#### Equation of Continuity

Technically the equation of continuity is not used as a prognostic equation for the REMO model, but the equations for the surface pressure and the vertical velocity in the $\eta$-system both are derived from it. For completeness it is hence given here as

<a id="eq:cont"></a>

$$
\begin{equation}
\label{eq:cont}
\dfdt{}\left(\dfdeta{p}\right) + \acosphi\left[\dfdlam{}\left(u\dfdeta{p}\right) + \dfdphi{}\left(v\cos{\varphi}\dfdeta{p}\right)\right] + \dfdeta{}\left(\dot{\eta}\dfdeta{p}\right) = 0
\end{equation}
$$

where $p$ is the hydrostatic pressure, $a = \SI{6371229}{m}$ the radius of earth, $\varphi$ and $\lambda$ the rotated latitude and longitude respectively, $u, v$ the zonal and meridional wind components, and $\dot{\eta} = \frac{D\eta}{Dt}$ the vertical velocity in the $\eta$-system. As pointed out earlier one of the main advantages of a terrain-following coordinate system is the simple formulation of vertical and in particular the lower boundary condition. Assuming that no mass transport happens through the upper or lower boundary, i.e., the interfaces to outer space and inner earth, the boundary conditions can simply be given as:

<a id="eq:vbc"></a>

$$
\begin{equation}
\label{eq:vbc}
\begin{split}
\etadot &= 0\ \text{at the upper boundary with}\ \eta = 0 \\
\etadot &= 0\ \text{at the lower boundary with}\ \eta = 1
\end{split}
\end{equation}
$$

<a id="ssubsec:remo_ps"></a>

#### Surface Pressure

Integrating [\[eq:cont\]](#eq:cont) from top to bottom of the atmosphere and employing the vertical boundary conditions [\[eq:vbc\]](#eq:vbc) yields a prognostic equation for the hydrostatic surface pressure $p_s$. The rate of change of $p_s$ is then given by:

<a id="eq:ps"></a>

$$
\begin{equation}
\label{eq:ps}
\frac{\partial p_s}{\partial t}
+ \frac{1}{a\cos\varphi}\intdeta{0}{1}{\frac{\partial}{\partial\lambda}\left(u\frac{\partial p}{\partial\eta}\right)
+ \frac{\partial}{\partial\varphi}\left(v\cos\varphi\frac{\partial p}{\partial\eta}\right)}
= 0
\end{equation}
$$

<a id="ssubsec:remo_uv"></a>

#### Wind Components

The evolution of the wind component in zonal direction $u$ is described by the following equation:

<a id="eq:u"></a>

$$
\begin{equation}
\label{eq:u}
\frac{\partial u}{\partial t} -
\frac{1}{\cos\varphi}Q\frac{\partial p}{\partial\eta}v\cos\varphi
+ \frac{1}{a\cos\varphi}\frac{\partial}{\partial\lambda}\left(\Phi+K\right)
+ \frac{RT_v}{a\cos\varphi}\frac{\partial\ln p}{\partial\lambda}
+ \dot\eta\frac{\partial u}{\partial\eta}
- D_u
= F_u
\end{equation}
$$

Here $Q$ denotes the absolute potential vorticity, $p$ the hydrostatic pressure, $\Phi$ the geopotential, $T_v$ the virtual temperature, $R = \SI{287.05}{J/(kg.K)}$ the gas constant for an ideal gas, $\etadot$ the vertical velocity and $D_u$ the horizontal diffusion of $u$. Likewise for the the wind component in meridional direction $v$ one has

<a id="eq:v"></a>

$$
\begin{equation}
\label{eq:v}
\frac{\partial v}{\partial t} -
Q\frac{\partial p}{\partial\eta}u
+ \frac{1}{a}\frac{\partial}{\partial\varphi}\left(\Phi+K\right)
+ \frac{RT_v}{a}\frac{\partial\ln p}{\partial\varphi}
+ \dot\eta\frac{\partial v}{\partial\eta}
- D_v
= F_v
\end{equation}
$$

where $D_v$ is the horizontal diffusion of $v$. The terms $F_u$ and $F_v$ represent diabatic and subscale, i.e., parameterized processes such as convection or turbulent boundary layer interactions. Since physical parameterizations are not the topic of this work and for reasons of brevity the reader is referred to the various sources cited in the [Physics](#subsec:remo_physics) section for detailed treatments. This also applies to related terms appearing in the remaining equations.

<a id="ssubsec:remo_T"></a>

#### Temperature

The thermodynamic equation is given by

<a id="eq:T"></a>

$$
\begin{equation}
\label{eq:T}
\dfdt{T} + \acosphi\left(u\dfdlam{T} + v\cosphi\dfdphi{T}\right) + \etadot\dfdeta{T} - D_T = \frac{\alpha\omega}{c_p} + F_T
\end{equation}
$$

where $T$ is the absolute temperature, $\alpha$ the specific volume, $\omega = \frac{dp}{dt}$ the vertical velocity in terms of the hydrostatic pressure $p$, $D_T$ the horizontal diffusion of temperature and $F_T$ changes in temperature due to subscale processes.

<a id="ssubsec:remo_Q"></a>

#### Specific Humidity, Cloud Water and Cloud Ice

The moist components of air are realized as passive tracers

<a id="eq:qd"></a>

$$
\begin{equation}
\label{eq:qd}
\dfdt{q_d} + \acosphi\left(u\dfdlam{q_d} + v\cosphi\dfdphi{q_d}\right) + \etadot\dfdeta{q_d} - D_{q_d} = F_{q_d}
\end{equation}
$$

<a id="eq:qw"></a>

$$
\begin{equation}
\label{eq:qw}
\dfdt{q_w} + \acosphi\left(u\dfdlam{q_w} + v\cosphi\dfdphi{q_w}\right) + \etadot\dfdeta{q_w} - D_{q_w} = F_{q_w}
\end{equation}
$$

<a id="eq:qi"></a>

$$
\begin{equation}
\label{eq:qi}
\dfdt{q_i} + \acosphi\left(u\dfdlam{q_i} + v\cosphi\dfdphi{q_i}\right) + \etadot\dfdeta{q_i} - D_{q_i} = F_{q_i}
\end{equation}
$$

with specific humidity $q_d$, cloud water $q_w$ and cloud ice $q_i$ and their horizontal diffusion terms $D_{q_d}, D_{q_w}, D_{q_i}$ respectively. Feedback mechanisms are included by using the virtual temperature $T_v$ in [\[eq:u\]](#eq:u) and [\[eq:v\]](#eq:v) instead of the absolute temperature $T$. As before $F_{q_d}, F_{q_w}$ and $F_{q_i}$ represent subscale interactions including for example phase conversions.

### Diagnostic Equations

Equations [\[eq:ps\]](#eq:ps) to [\[eq:qi\]](#eq:qi) constitute a closed system that can in principle be solved for the prognostic variables $p_s, u, v, T, q_d, q_w$ and $q_i$. First however, the auxiliary quantities – such as for instance the geopotential $\Phi$ or the absolute potential vorticity $Q$ – appearing in these equations have to be expressed in terms of the prognostic variables. Therefore, in this section the definitions of these diagnostic quantities will be introduced.

#### Pressure

Equation [\[eq:ps\]](#eq:ps) references the pressure $p$ at arbitrary levels. In hybrid pressure based coordinates the pressure at a given level is a linear function of the surface pressure $p_s$ and the vertical coordinate $\eta$. With the definitions in the [Vertical Coordinate System](#subsec:vert_coord_system) section one can write:

$$
p = A(\eta) + B(\eta)\cdot p_s
$$

#### Potential Absolute Vorticity

The potential absolute vorticity $Q$ is needed to evaluate the momentum equations [\[eq:u\]](#eq:u) and [\[eq:v\]](#eq:v). It is given by

<a id="eq:pav"></a>

$$
\begin{equation}
\label{eq:pav}
Q = \left(\dfdeta{p}\right)^{-1}\left(f + \acosphi\left(\dfdlam{v}-\dfdphi{u\cos\varphi}\right)\right)
\end{equation}
$$

where $f$ is the Coriolis force. According to [\[eq:coriolis\]](#eq:coriolis) this term can be written

$$
f = 2\Omega\left(\sin\varphi\sin\varphi^N + \cos\varphi\cos\varphi^N\cos\left(\lambda-\lambda^N\right)\right)
$$

with

$$
\Omega = \SI{7.29211e-5}{s^{-1}}
$$

the angular velocity.

#### Geopotential

In a hydrostatic model such as REMO the geopotential is characterized by the balance of a gravity and a buoyancy term. Essentially this balance is the residual of the third equation of motion under hydrostatic conditions and given by

<a id="eq:hydro_eta"></a>

$$
\begin{equation}
\label{eq:hydro_eta}
-RT_v\dfdeta{\ln{p}} = \dfdeta{\Phi}
\end{equation}
$$

and consequently the geopotential can be recovered by vertical integration from the bottom of the atmosphere to a given height $\eta$:

<a id="eq:geop"></a>

$$
\begin{equation}
\label{eq:geop}
\Phi = \Phi_s - R\intdeta{1}{\eta}{T_v\dfdeta{\ln{p}}}
\end{equation}
$$

The term $\Phi_s = g\cdot z_s$ denotes the surface geopotential with the height above mean sea level $z_s$.

#### Kinetic Energy

Term $K$ in the momentum equations [\[eq:u\]](#eq:u) and [\[eq:v\]](#eq:v) represents the kinetic energy per unit mass. It is given by

<a id="eq:kin"></a>

$$
\begin{equation}
\label{eq:kin}
K = \frac{1}{2}\left(u^2 + v^2\right)
\end{equation}
$$

#### Virtual Temperature

The virtual temperature $T_v$ can be expressed as a function of the absolute temperature $T$ and the moist components of air $q_d, q_w$ and $q_i$ as

<a id="eq:vtemp"></a>

$$
\begin{equation}
\label{eq:vtemp}
T_v = T\left(1 + \left(\frac{R_D}{R} - 1\right)q_d - \left(q_w + q_i\right)\right)
\end{equation}
$$

where $R_d = \SI{461.51}{J/(kg.K)}$ is the gas constant for water vapor.

#### Vertical Velocity in the $\eta$-System

A diagnostic equation for the vertical velocity $\etadot$, i.e., the change of the vertical coordinate $\eta$ following an air parcel along its trajectory, can be derived from [\[eq:cont\]](#eq:cont). Integrating from top of the atmosphere to a given height $\eta$ yields

<a id="eq:etadot"></a>

$$
\begin{equation}
\label{eq:etadot}
\etastar = -\left(\frac{\partial p}{\partial p_s}\right)\dfdt{p_s} - \acosphi\intdeta{0}{\eta}{\frac{\partial}{\partial\lambda}\left(u\frac{\partial p}{\partial\eta}\right)
+ \frac{\partial}{\partial\varphi}\left(v\cos\varphi\frac{\partial p}{\partial\eta}\right)}
\end{equation}
$$

with the auxiliary quantity $\etastar = \etadot\dfdeta{p}$.

#### Specific Volume

The specific volume $\alpha$ can be derived from the equation of state which can be written as:

<a id="eq:alpha"></a>

$$
\begin{equation}
\label{eq:alpha}
\alpha = \frac{R T_v}{p}
\end{equation}
$$

Note that for a dry atmosphere [\[eq:alpha\]](#eq:alpha) simply reduces to the ideal gas equation.

#### Vertical Velocity in the $p$-System

The $\frac{\alpha\omega}{c_p}$ term appearing in the thermodynamic equation [\[eq:T\]](#eq:T) is related to the conversion of potential and kinetic energy. A diagnostic expression for $\omega$ can be found by direct differentiation of $\omega = \frac{Dp}{Dt}$ and substituting equation [\[eq:etadot\]](#eq:etadot). This yields:

<a id="eq:omega"></a>

$$
\begin{equation}
\label{eq:omega}
\begin{split}
\frac{\omega}{p} = -\frac{1}{p}\left[\acosphi\intdeta{0}{\eta}{\frac{\partial}{\partial\lambda}\left(u\frac{\partial p}{\partial\eta}\right)
+ \frac{\partial}{\partial\varphi}\left(v\cos\varphi\frac{\partial p}{\partial\eta}\right)}\right] + \\
\acosphi\left(u\dfdlam{\ln{p}} + v\cosphi\dfdphi{\ln{p}}\right)
\end{split}
\end{equation}
$$

#### Initial- and Boundary Conditions

With the definitions of this section equations [\[eq:ps\]](#eq:ps)–\`\[eq:qi\] \<#eq:qi\>\`\_\_ constitute a closed system that can in principle be solved for the prognostic variables $p_s, u, v, T, q_i, q_d, q_w$. This depends of course on the provision of suitable initial and boundary conditions. For the initial conditions the values of the prognostic variables are prescribed at the initial time and for the whole computational domain. In practice simulations of historical climate or reanalysis data are used to acquire appropriate initial values. For the vertical boundary an appropriate condition has already been established with [\[eq:vbc\]](#eq:vbc). In case of a global model no further boundary conditions would be required. REMO however is a regional model and therefore also requires suitable conditions at the lateral boundaries of the domain. Again such values can be acquired from driving model simulations, both global and regional ones, or reanalysis data.

However – unlike for the vertical boundary – there is no obvious way to impose the resulting values for the prognostic variables near the lateral boundary. In REMO this is resolved by gradually relaxing the prognostic variables towards a specified reference state at the boundary according to [@Davies1976]. For any prognostic variable $\psi$ with given reference state $\psi_R$ at the lateral boundary, an additional relaxation term of the form $\mu_R\left(\psi-\psi_R\right)$ results on the right hand side of the respective prognostic equation [\[eq:ps\]](#eq:ps)–\`\[eq:qi\] \<#eq:qi\>\`\_\_. The relaxation factor $\mu_R$ is chosen in such a way that one has $\mu_R = 1$ at the lateral boundary and a rapid but smooth decay towards zero outside of the boundary.

Consequently, in practice $\mu_R$ is essentially zero everywhere but in a boundary zone of generally less than a dozen grid cells. In this way the driving values are imposed only at the boundary. At the same time the boundary zone allows for a smooth transition between the inner domain characterized by regional dynamics and the lateral boundary dominated by the forcing patterns. This strategy is effective but also likely to cause numerical noise near the lateral boundaries. In practice simulation results within the boundary zone are therefore treated cautiously and often excluded from analysis for increased robustness.

## Discretization

In the last section the continuous equations of motions in the hybrid terrain-following $\eta$-coordinate were given and appropriate initial and boundary conditions were specified. Mathematically this should ensure the existence and uniqueness of a solution for which the given equation system [\[eq:ps\]](#eq:ps)–\`\[eq:qi\] \<#eq:qi\>\`\_\_ can then be solved. However, in general complex partial differential equations can not be solved explicitly, i.e., in closed form (bibliography entry needed: Duran2010). Instead solutions to such systems are typically approximated numerically, e.g., on high performance computing systems owing to the complexity of the task. Any computer can by its very nature only represent a finite number of distinct states, e.g., due to finite memory and a number of other limitations. On the other hand the system [\[eq:ps\]](#eq:ps)–\`\[eq:qi\] \<#eq:qi\>\`\_\_ – formulated in a mathematical continuum – can assume an infinite number of states.

In other words: computer systems are in general unable to solve such systems directly. Instead the equations first have to be rendered into a discrete form, i.e., one that requires only a finite number of unknowns to represent the state of the system across the domain of interest. Naturally, this representation will – except for very simple states – be only an approximation to the true solution of the underlying equation system. The more discrete points are used to represent the system, the better this approximation will be. Each gridbox represents a single value for each prognostic variable. With more gridboxes per area, local structures including topographic features can be resolved in greater detail. In the following equations [\[eq:ps\]](#eq:ps)–\`\[eq:qi\] \<#eq:qi\>\`\_\_ will be cast into a discrete form that facilitates the approximation of solutions on computer systems.

### Grid Structure and Discrete Operators

First, an overview of the discrete structure employed in the REMO model is given. As mentioned before the idea is to approximate a mathematical continuum by a finite number of data points distributed within the region of interest.

#### Horizontal Grid

Horizontally REMO employs the so called Arakawa-C grid [@Arakawa1977]. The main feature of this grid is that not all prognostic variables are distributed along the same discrete points, i.e., the grid is staggered. The main discretization points are labeled with full indices $(i, j)$ as shown in the diagram below.

<a id="fig:arakawac"></a>

![Staggered Arakawa-C grid used by REMO](images/cgrid.png)

*Horizontal placement of the Arakawa-C grid variables.*

At these points (shown as diamond nodes), often referred to as mass points, all the prognostic variables except for the horizontal wind components are located. The mass points are placed equidistantly within the rotated coordinate system with increments of $\Delta\lambda$ and $\Delta\varphi$, where in REMO generally $\Delta\lambda = \Delta\varphi$. If one thinks of mass points as the centers of computational cells (dashed lines in the diagram) the horizontal wind components $u$ and $v$ are placed at the interfaces of those cells. That is, the $u$-component is displaced to the right by $\frac{\Delta\lambda}{2}$ and the $v$-component upwards by $\frac{\Delta\varphi}{2}$. Consequently, u-points labeled with indices $(\iph,j)$ and $(i,\jph)$ for v-points respectively. The vorticity $\zeta$ is displaced in both horizontal directions and labeled $(\iph, \jph)$. Note that despite being equidistantly chosen within the computational space (i.e., the rotated longitude-latitude system) in physical space (i.e., the geographical system) the effective horizontal resolution differs between the cells. This is most notably seen towards the poles due to meridional convergence.

#### Vertical Grid

Vertically the model is discretized with the so called Lorenz grid. Again the main feature of this grid is the staggering of its variables as illustrated in the diagram below. The solid lines are referred to as full layers and here all prognostic variables are located except for the (surface) pressure. That (as well as the diagnostic quantities $\Phi$ and $\etadot$) is instead located on half layers, halfway between the full layers.

This construction is somewhat similar to the horizontal placement of variables, but note one of the main differences. In the horizontal arrangement the discretization points are distributed equidistantly at least within the rotated coordinate system. In the vertical grid this is generally not the case. Instead the vertical resolution in the $\eta$-system can differ substantially between different computational cells. Essentially the $\eta$-points at which the variables are to be evaluated are chosen freely and do not change over the course of a simulation. Note however that again a distinction between the computational space and the physical space has to be made. Unlike the horizontal resolution which in physical space varies between cells but is constant in time, the vertical resolution in physical space generally changes in every timestep depending on the value of the surface pressure.

The initial resolution (i.e., based on a reference pressure) in practice is chosen such that the planetary boundary layer is well-resolved. With increasing height the resolution becomes much coarser. For instance the lowest layer in standard setups often is only about 30 m thick, where the highest layers can reach thicknesses of 3 km and more. For the labeling of grid indices in the vertical $k$ is used for full and $\kph$ for half layers. For instance a discrete temperature value on the grid is written $T_{ijk}$. Note however that in most cases one or several of the indices can be inferred from context. Therefore the same value will often be denoted as $T_{ij}$ or $T_k$ instead to improve the readability of formulas.

<a id="fig:lorenz"></a>

![Full and half vertical levels in the REMO grid](images/lorenz.png)

*Illustration of the Lorenz vertical staggering.*

#### Finite Difference and Averaging Operators

To construct a closed discrete equation system that allows computing the prognostic variables at the discretization points, the continuous equations have to be rendered into a discrete form. The main difficulty here is the approximation of the horizontal and vertical derivatives. In REMO finite-difference approximations, more specifically so called centered-differences, are used to achieve this. The main advantage of centered-differences is that they in principle allow for second order approximations of the derivatives, i.e., with increasing resolution $\Delta\lambda, \Delta\varphi$ the discretization error will tend to zero quadratically. At the same time, centered-differences are comparatively easy to implement in contrast to approximations that allow even higher orders of approximation. As discussed above the staggered nature of the computational grid facilitates the use of centered differences, making them the natural choice for REMO.

However, the use of staggered grids also requires in some places the transfer of quantities at mass points to $u$- or $v$-points and vice versa. The same applies to the vertical grid points. To achieve this a simple averaging approach is used which also retains the order of approximation.

The difference operators are defined as follows:

<a id="eq:deltaphilam"></a>

$$
\begin{equation}
\label{eq:deltaphilam}
\begin{split}
\delta_\lambda\psi &= \frac{\psi_{i+1j}-\psi_{ij}}{\Delta\lambda} \\
\delta_\varphi\psi &= \frac{\psi_{ij+1}-\psi_{ij}}{\Delta\varphi}
\end{split}
\end{equation}
$$

where $\psi$ is any quantity located at mass-points, such as virtual temperature $T_v$ or surface pressure $p_s$. Note that according to equation [\[eq:deltaphilam\]](#eq:deltaphilam) the discrete differences of such quantities in $\lambda$-direction are defined at $u$-points, and the ones in $\varphi$-direction at $v$-points respectively. At these points the operators in [\[eq:deltaphilam\]](#eq:deltaphilam) constitute second-order accurate centered-differences. For quantities located on $u$- or $v$-points one likewise defines

<a id="eq:deltaphilamuv"></a>

$$
\begin{equation}
\label{eq:deltaphilamuv}
\begin{split}
\delta_\lambda\psi &= \frac{\psi_{\iph j}-\psi_{\imh j}}{\Delta\lambda} \\
\delta_\varphi\psi &= \frac{\psi_{i\jph}-\psi_{i\jmh}}{\Delta\varphi}
\end{split}
\end{equation}
$$

and note that the operators [\[eq:deltaphilamuv\]](#eq:deltaphilamuv) are defined at mass-points, i.e., at grid cells labeled with full indices $(i, j)$.

It is in some cases required to evaluate quantities naturally situated at $u-$ or $v-$points at mass points and vice versa. The following average operators allow for a simple but effective conversion:

<a id="eq:avgmass"></a>

$$
\begin{equation}
\label{eq:avgmass}
\begin{split}
\overline{\psi}^\lambda = \frac{\psi_{i+1 j} + \psi_{i j}}{2} \\
\overline{\psi}^\varphi = \frac{\psi_{i j+1} + \psi_{i j}}{2}
\end{split}
\end{equation}
$$

Analogously, for those quantities located on u- or v-points one instead has:

<a id="eq:avguv"></a>

$$
\begin{equation}
\label{eq:avguv}
\begin{split}
\overline{\psi}^\lambda = \frac{\psi_{\iph j} + \psi_{\imh j}}{2} \\
\overline{\psi}^\varphi = \frac{\psi_{i\jph} + \psi_{i\jmh}}{2}
\end{split}
\end{equation}
$$

Vertically one has to convert quantities located on half-layers to full-layers occasionally and this is again achieved by means of vertical averaging:

<a id="eq:avgvert"></a>

$$
\begin{equation}
\label{eq:avgvert}
\begin{split}
\overline{\psi}^\eta &= \frac{\psi_{\kph}+\psi_{\kmh}}{2}
\end{split}
\end{equation}
$$

Note that generally indices are omitted wherever they can be inferred from context. For instance, in [\[eq:avgvert\]](#eq:avgvert) all references to the horizontal indices $i$ and $j$ are omitted as they are not relevant for the vertical averaging.

#### Leapfrog Time Integration

With the previously defined horizontal and vertical difference operators the spatial derivatives can be approximated. However, time derivatives also need to be approximated by suitable finite-differences. In REMO the leapfrog scheme is used for this purpose. Each prognostic equation can be written in the general form

<a id="eq:lfroggen"></a>

$$
\begin{equation}
\label{eq:lfroggen}
\frac{\partial\psi}{\partial t} + A^d(\psi)\psi + A^n(\psi)\psi = 0
\end{equation}
$$

where $A^d$ represents all adiabatic terms and $A^n$ all the other terms (i.e., from parameterizations). Then the leapfrog scheme can be given as

<a id="eq:leapfrog"></a>

$$
\begin{equation}
\label{eq:leapfrog}
\frac{\psi^{t+\Delta t} - \psi^{t-\Delta t}}{2\Delta t} = -\left(A^d(\psi^t)\psi^t + A^n(\psi^{t-\Delta t})\psi^{t-\Delta t}\right)
\end{equation}
$$

where $\Delta t > 0$ is a predefined time increment. Note how in equation [\[eq:leapfrog\]](#eq:leapfrog) the adiabatic and nonadiabatic terms are evaluated at different timesteps.

### Prognostic Equations

With these prerequisites at hand the discrete prognostic equations can be given. The general procedure is straightforward: occurrences of prognostic variables are replaced by their discrete values at the respective grid points. Likewise, derivatives of these variables are discretized according to the operator definitions given in the preceding section. Wherever necessary average operators are used to ensure consistency between all terms in the equation. All quantities in one equation must either be located at mass points or at cell interfaces in the horizontal and on either full or half-layers in the vertical.

#### Surface Pressure

Approximating the integral in [\[eq:ps\]](#eq:ps) with the midpoint rule one has for the surface pressure at mass points

<a id="eq:psdsc"></a>

$$
\begin{equation}
\label{eq:psdsc}
\left(\frac{p_s^{t+\Delta t} - p_s^{t-\Delta t}}{2\Delta t}\right)_{ij} = -\frac{1}{a\cos{\varphi_j}}\sum_{l=1}^{k_m}{\left[\delta_\lambda U_l + \delta_\varphi\left(V_l\cos{\varphi}\right)\right]}
\end{equation}
$$

where $k_m$ is the number of vertical levels. Note that in REMO $k = 1$ denotes the highest level and $k = k_m$ the lowest one above the ground.

#### Wind Components

Equation [\[eq:u\]](#eq:u) yields

<a id="eq:udsc"></a>

$$
\begin{equation}
\label{eq:udsc}
\begin{split}
&\left(\frac{u^{t+\Delta t}_k - u^{t-\Delta t}_k}{2\Delta t}\right)_{\iph j} - \frac{1}{\cos{\varphi_j}}\overline{Q_k}^\varphi\overline{V_k{\cos{\varphi}}}^{\lambda,\varphi} + \frac{1}{a\cos{\varphi_j}}\delta_\lambda\left(\Phi_k+K_k\right)\\ &+ \frac{R\overline{T_{vk}}^\lambda}{a\cos{\varphi_j}}\delta_\lambda\ln{p_k} + \frac{1}{\overline{\Delta p_k}^\lambda}\overline{\overline{\etastar}^\lambda\Delta_\eta\overline{u_k}^{2t}}^\eta = D_{uk} + F_{uk}
\end{split}
\end{equation}
$$

for the horizontal wind component at $u$-points. Likewise equation [\[eq:v\]](#eq:v) at $v$-points results in:

<a id="eq:vdsc"></a>

$$
\begin{equation}
\label{eq:vdsc}
\begin{split}
&\left(\frac{v^{t+\Delta t} - v^{t-\Delta t}}{2\Delta t}\right)_{i\jph} + \overline{Q_k}^\lambda\overline{U_k}^{\lambda,\varphi} + \frac{1}{a}\delta_\varphi\left(\Phi_k+K_k\right)\\ &+ \frac{R\overline{T_{vk}}^\varphi}{a}\delta_\varphi\ln{p_k}+ \frac{1}{\overline{\Delta p_k}^\varphi}\overline{\overline{\etastar}^\varphi\Delta_\eta\overline{v_k}^{2t}}^\eta = D_{vk} + F_{vk}
\end{split}
\end{equation}
$$

#### Temperature

The discrete version of the thermodynamic equation [\[eq:T\]](#eq:T) takes the form:

<a id="eq:Tdsc"></a>

$$
\begin{equation}
\label{eq:Tdsc}
\begin{split}
&\left(\frac{T_k^{t+\Delta t} - T_k^{t-\Delta t}}{2\Delta t}\right)_{ij} + \frac{1}{a\cos{\varphi_j}\Delta p_k}\left(\overline{U_k\delta_\lambda T_k}^\lambda + \overline{V_k\cos{\varphi}\delta_\varphi T_k}^\varphi\right)\\ &+ \frac{1}{\Delta p_k}\overline{\etastar\Delta_\eta\overline{T_k}^{2t}}^\eta = \alpha_k\omega_k + D_{Tk} + F_{Tk}
\end{split}
\end{equation}
$$

#### Specific Humidity, Cloud Water and Cloud Ice

The structural similarity of equations [\[eq:qd\]](#eq:qd)–\`\[eq:qi\] \<#eq:qi\>\`\_\_ naturally carries over into these discrete representations:

<a id="eq:qddsc"></a>

$$
\begin{equation}
\label{eq:qddsc}
\begin{split}
&\left(\frac{q_{dk}^{t+\Delta t} - q_{dk}^{t-\Delta t}}{2\Delta t}\right)_{ij} + \frac{1}{a\cos{\varphi_j}\Delta p_k}\left(\overline{U_k\delta_\lambda q_{dk}}^\lambda + \overline{V_k\cos{\varphi}\delta_\varphi q_{dk}}^\varphi\right)\\ &+ \frac{1}{\Delta p_k}\overline{\etastar\Delta_\eta\overline{q_{dk}}^{2t}}^\eta = D_{q_dk} + F_{q_dk}
\end{split}
\end{equation}
$$

<a id="eq:qwdsc"></a>

$$
\begin{equation}
\label{eq:qwdsc}
\begin{split}
&\left(\frac{q_{wk}^{t+\Delta t} - q_{wk}^{t-\Delta t}}{2\Delta t}\right)_{ij} + \frac{1}{a\cos{\varphi_j}\Delta p_k}\left(\overline{U_k\delta_\lambda q_{wk}}^\lambda + \overline{V_k\cos{\varphi}\delta_\varphi q_{wk}}^\varphi\right)\\ &+ \frac{1}{\Delta p_k}\overline{\etastar\Delta_\eta\overline{q_{wk}}^{2t}}^\eta = D_{q_wk} + F_{q_wk}
\end{split}
\end{equation}
$$

<a id="eq:qidsc"></a>

$$
\begin{equation}
\label{eq:qidsc}
\begin{split}
&\left(\frac{q_{ik}^{t+\Delta t} - q_{ik}^{t-\Delta t}}{2\Delta t}\right)_{ij} + \frac{1}{a\cos{\varphi_j}\Delta p_k}\left(\overline{U_k\delta_\lambda q_{ik}}^\lambda + \overline{V_k\cos{\varphi}\delta_\varphi q_{ik}}^\varphi\right)\\ &+ \frac{1}{\Delta p_k}\overline{\etastar\Delta_\eta\overline{q_{ik}}^{2t}}^\eta = D_{q_ik} + F_{q_ik}
\end{split}
\end{equation}
$$

### Diagnostic Equations

Equations [\[eq:psdsc\]](#eq:psdsc)–\`\[eq:qidsc\] \<#eq:qidsc\>\`\_\_ constitute the discrete equation system that will be solved in each timestep. The required discrete forms of the auxiliary and diagnostic quantities will be given in the following.

#### Pressure

Equation [\[eq:akbkps\]](#eq:akbkps) yields the discrete pressure on half layers:

<a id="eq:pakbkdsc"></a>

$$
\begin{equation}
\label{eq:pakbkdsc}
p_{\kph} = A_{\kph} + B_{\kph}\cdot p_s
\end{equation}
$$

The discrete renditions of $A$ and $B$ here can simply be derived by evaluating equations [\[eq:ak\]](#eq:ak) and [\[eq:bk\]](#eq:bk) at the given discrete $\eta$-levels. These can as mentioned be arbitrarily chosen before the start of a simulation and remain constant afterwards. Often pressure values on full layers will be required instead:

<a id="eq:pfdsc"></a>

$$
\begin{equation}
\label{eq:pfdsc}
p_k = \frac{p_\kph + p_\kmh}{2}
\end{equation}
$$

#### Potential Absolute Vorticity

Equation [\[eq:pav\]](#eq:pav) yields the discrete form

<a id="eq:pavdsc"></a>

$$
\begin{equation}
\label{eq:pavdsc}
Q_k = \frac{1}{\overline{\Delta p_k a\cos{\varphi}}^{\lambda,\varphi}}\left[\overline{f}^{\lambda\varphi}a\overline{\cosphi}^\lambda + \delta_\lambda v_k - \delta_\varphi\left(u_k\cosphi\right)\right]
\end{equation}
$$

where discrete values of $f$ can be evaluated with equation [\[eq:coriolis\]](#eq:coriolis).

#### Geopotential

Applying once more the midpoint rule to the integral in equation [\[eq:geop\]](#eq:geop) gives for the geopotential on half layers:

<a id="eq:geopdsch"></a>

$$
\begin{equation}
\label{eq:geopdsch}
\Phi_{\kph} = \Phi_s + R\sum_{l=k+1}^{k_m}{T_{vl}\ln{\frac{p_\lph}{p_\lmh}}}
\end{equation}
$$

From here full layer geopotentials are computed by averaging:

<a id="eq:geopdscf"></a>

$$
\begin{equation}
\label{eq:geopdscf}
\Phi_k = \frac{\Phi_\kph + \Phi_\kmh}{2}
\end{equation}
$$

#### Kinetic Energy

The discrete kinetic energy simply amounts to:

<a id="eq:kindsc"></a>

$$
\begin{equation}
\label{eq:kindsc}
K_k = \frac{1}{2}\left(\overline{u_k^2}^\lambda + \frac{1}{\cos{\varphi_j}}\overline{v_k^2\cosphi}^\varphi\right)
\end{equation}
$$

#### Virtual Temperature

For the discrete virtual temperature the discrete values of temperature and moisture variables simply have to be substituted into equation [\[eq:vtemp\]](#eq:vtemp):

<a id="eq:vtempdsc"></a>

$$
\begin{equation}
\label{eq:vtempdsc}
T_{vk} = T_k\left(1 + \left(\frac{R_D}{R} - 1\right)q_{dk} - \left(q_{wk} + q_{ik}\right)\right)
\end{equation}
$$

#### Vertical Velocity in the $\eta$-System

Equation [\[eq:etadot\]](#eq:etadot) reads in discrete form:

<a id="eq:etadotdsc"></a>

$$
\begin{equation}
\label{eq:etadotdsc}
\begin{split}
&\etastar_{ij\kph} = b_\kph\frac{1}{a\cos{\varphi_j}}\sum_{l=1}^{k_m}{\left[\delta_\lambda U_l + \delta_\varphi\left(V_l\cos{\varphi}\right)\right]}\\ &-\frac{1}{a\cos{\varphi_j}}\sum_{l=1}^{k}{\left[\delta_\lambda U_l + \delta_\varphi\left(V_l\cos{\varphi}\right)\right]}
\end{split}
\end{equation}
$$

#### Vertical Advection

The vertical advection terms are discretized as follows

<a id="eq:vadvudsc"></a>
<a id="eq:vadvvdsc"></a>

$$
\begin{equation}
\label{eq:vadvudsc}
\begin{aligned}
\begin{aligned}
&\left(\etadot\dfdeta{u}\right)_{\iph jk} = \frac{1}{\overline{\Delta p_k}^\lambda}\overline{\overline{\etastar}^\lambda\Delta_\eta\overline{u_k}^{2t}}^\eta \\ &= \frac{1}{2\overline{\Delta p_k}^\lambda}\left[\overline{\etastar_\kph}^\lambda\left(\overline{u_{k+1}}^{2t} - \overline{u_k}^{2t}\right) + \overline{\etastar_\kmh}^\lambda\left(\overline{u_{k}}^{2t} - \overline{u_{k-1}}^{2t}\right)\right]\nonumber \\
&\left(\etadot\dfdeta{v}\right)_{i\jph k} = \frac{1}{\overline{\Delta p_k}^\varphi}\overline{\overline{\etastar}^\varphi\Delta_\eta\overline{v_k}^{2t}}^\eta \\ &= \frac{1}{2\overline{\Delta p_k}^\varphi}\left[\overline{\etastar_\kph}^\varphi\left(\overline{v_{k+1}}^{2t} - \overline{v_k}^{2t}\right) + \overline{\etastar_\kmh}^\varphi\left(\overline{v_{k}}^{2t} - \overline{v_{k-1}}^{2t}\right)\right]\nonumber
\end{aligned}
\end{aligned}
\end{equation}
$$

where $\psi^{2t} = \frac{\psi^{t+\Delta t} - \psi^{t-\Delta t}}{2}$. This approach is often referred to as the Crank-Nicolson scheme. The important point is the presence of unknowns at time level $t + \Delta t$ in the three different levels $k-1, k$ and $k+1$. This means that equations [\[eq:vadvudsc\]](#eq:vadvudsc) and [\[eq:vadvvdsc\]](#eq:vadvvdsc) constitute an implicit approach. As will be seen later this requires the solution of a linear equation system in every timestep.

<a id="subsec:solve"></a>

### Solution of the Discrete Equations

In the preceding sections the continuous equations [\[eq:ps\]](#eq:ps)–\`\[eq:qi\] \<#eq:qi\>\`\_\_ were rendered into the discrete form [\[eq:psdsc\]](#eq:psdsc)–\`\[eq:qidsc\] \<#eq:qidsc\>\`\_\_ to facilitate the approximation of solutions on computer systems. In this section it will be detailed how the resulting equation system can be solved for the discrete values of the prognostic variables. With some reordering all the discrete prognostic equations – with exception of the surface pressure that does not contain implicit components – can be written in the general form

<a id="eq:abcd"></a>

$$
\begin{equation}
\label{eq:abcd}
A_k(\psi^{t+\Delta t}_{k-1}) + B_k(\psi^{t+\Delta t}_{k}) + C_k(\psi^{t+\Delta t}_{k+1}) = D_k
\end{equation}
$$

where $\psi$ is the prognostic variable of interest. For reasons of brevity the exact form of the coefficients $A_k, B_k, C_k$ and $D_k$ is not given here and the reader is instead referred to the literature and specifically (bibliography entry needed: emdm). Iterated over all levels $k=1,\dots,k_m$ equation [\[eq:abcd\]](#eq:abcd) then yields a tridiagonal system that can be solved with standard methods. In REMO the system is solved using the well-known Thomas algorithm. Note that $D_k$ also contains values of the prognostic variable, albeit only those at previous timesteps $t-\Delta t$ and $t$.

### Semi-Implicit Correction

The previously presented scheme is – with the exception of vertical advection – purely explicit. In practice however the model is almost always run with additional implicit components. Since in REMO these components can be switched on and off the term semi-implicit correction is often used. First, the (mostly) explicit forecast is computed according to the preceeding section. Then terms that are known to cause gravity waves are corrected for by averaging the linear components of those terms in time.

The main advantage of the semi-implicit approach is the ability to use larger timesteps that would otherwise be prohibitive as a consequence of the CFL-criterion (bibliography entry needed: Duran2010). The CFL-criterion essentially ensures that waves do not travel across more than one gridbox per timestep. On the flipside the semi-implicit scheme requires more computational effort, as the updated values of the prognostic equations must first be derived from an appropriate equation system. For REMO this results in a Helmholtz equation, that is quite difficult to solve. Nevertheless the much larger timestep that can be used with the semi-implicit correction generally outweighs this disadvantage. This work will mostly be concerned with the explicit parts of the model and hence a detailed description of the semi-implicit correction is beyond the scope. Instead the reader is referred to the literature and specifically to [@Simmons1981] for an in-depth treatment.

### Asselin Filter

To complete a prediction step the Asselin filter has to be applied to the intermediate results. This is required to ensure the stability of the leapfrog time integration scheme. With the definitions of equation [\[eq:lfroggen\]](#eq:lfroggen) the Asselin filter takes the form

<a id="eq:asselin"></a>

$$
\begin{equation}
\label{eq:asselin}
\psi^{t+\Delta t} = \overline{\psi}^{t-\Delta t} - 2\Delta t A^d(\psi^t)\psi^t - 2\Delta t A^n(\psi^{t-\Delta t})\overline{\psi}^{t-\Delta t}
\end{equation}
$$

where $\overline{\psi}$ denotes the filtered values.

This completes the introduction into the REMO dynamical core. In the next chapter the notations and definitions given here will serve as the basis for taking a closer look at the pressure gradient force in REMO and the particular problems arising from its computation.
