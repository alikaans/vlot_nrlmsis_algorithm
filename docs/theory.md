# Physics and control equations

## 1. Mission variable

$a$ is the mean semimajor axis of the near-circular orbit. The reference Earth radius is $R_e=6,378,137$ m, the reference semimajor axis is $a_0=R_e+300,000$ m, and the offset is $x=a-a_0$. The atmosphere table uses $h_r=a-R_e$ as its height coordinate. The model converts this coordinate to geodetic altitude before calling MSIS. For a fixed semimajor axis, geodetic altitude varies with latitude.

## 2. Historical atmosphere inputs

For each UTC day $d$, the model uses the previous day’s observed solar radio flux $F_{10.7}(d-1)$. The centered 81-day mean is

$$
\overline F_{81}(d)=\frac{1}{81}\sum_{j=-40}^{40}F_{10.7}(d+j)
$$

Flux values use solar flux units (sfu). The code reads the daily $A_p$ and the three-hour $a_p$ bins beginning at 00, 03, 06, 09, 12, 15, 18, and 21 UTC from the GFZ file. With $p_k$ denoting the current three-hour bin, the storm-mode input vector is

$$
\left[A_p,\ p_k,\ p_{k-1},\ p_{k-2},\ p_{k-3},\
\tfrac18\sum_{j=4}^{11}p_{k-j},\
\tfrac18\sum_{j=12}^{19}p_{k-j}\right]
$$

The history continues into preceding days across UTC midnight. The program sends this vector to `pymsis.calculate` with `geomagnetic_activity=-1`. Historical indices drive the density calculation. The atmosphere uses no synthetic random perturbations.

## 3. Orbit sampling and WGS84 coordinates

For fixed inclination $i$ and right ascension of the ascending node $\Omega$, sample the circular orbit at arguments of latitude $u_j=2\pi j/N$. The matrices $R_z$ and $R_x$ rotate about their respective axes. With circular speed $v=\sqrt{\mu/a}$,

$$
\mathbf r_j=R_z(\Omega)R_x(i)\begin{bmatrix}a\cos u_j\\a\sin u_j\\0\end{bmatrix},\qquad
\mathbf v_j=R_z(\Omega)R_x(i)\begin{bmatrix}-v\sin u_j\\v\cos u_j\\0\end{bmatrix}.
$$

The equally weighted samples span a full circle at each atmosphere time. Greenwich mean sidereal angle gives the Earth-fixed longitude. For $D$ days and $T_c=D/36525$ centuries since noon on J2000, the angle in degrees is

$$
\theta_G=280.46061837+360.98564736629D+0.000387933T_c^2-T_c^3/38710000
$$

The time conversion uses UTC as an approximation to UT1. Latitude and altitude use the WGS84 flattening $f$, with $e^2=f(2-f)$ and $p=\sqrt{r_x^2+r_y^2}$. The geodetic latitude $\phi$ is found by iterating

$$
N_\phi=\frac{R_e}{\sqrt{1-e^2\sin^2\phi}},\qquad
\phi=\operatorname{atan2}(r_z+e^2N_\phi\sin\phi,\ p)
$$

The geodetic altitude is $h_g=p\cos\phi+r_z\sin\phi-R_e\sqrt{1-e^2\sin^2\phi}$. For each sample, MSIS returns total mass density $\rho_j$ and local temperature $T_j$ from $(t,\lambda,\phi,h_g,F_{10.7},\overline F_{81},\mathbf a_p)$.

## 4. Relative flow and orbit-averaged drag

The atmosphere co-rotates with Earth as a rigid body. Set $\boldsymbol\omega=(0,0,\omega_e)$, $\hat{\mathbf v}_j=\mathbf v_j/|\mathbf v_j|$, and $\mathbf v_{r,j}=\mathbf v_j-\boldsymbol\omega\times\mathbf r_j$. The magnitude of the tangential drag component affecting the semimajor axis and its orbital mean are

$$
D_j=\tfrac12\rho_j C_DA\,|\mathbf v_{r,j}|\,(\mathbf v_{r,j}\cdot\hat{\mathbf v}_j),
\qquad
\overline D(a,t)=\tfrac1N\sum_jD_j
$$

The second velocity factor projects the flow onto the orbital tangent. The drag coefficient $C_D=2.2$ and area $A=0.04\ \text{m}^2$ are constant. The model stores orbit-averaged density $\overline\rho=\sum\rho_j/N$ and temperature $\overline T=\sum T_j/N$ for diagnostics. The drag calculation uses the total MSIS mass density directly and does not estimate a species-dependent drag coefficient.

By default, the table samples UTC in 300 s intervals and uses 24 points per orbit. The nominal height $h_r$ spans 200 to 400 km on a 5 km grid. Each 300 s interval holds the atmosphere at its starting value. The code interpolates $\log\overline D$ linearly in height. Integration steps align with the atmosphere intervals and use the same table slice across all four RK4 stages. A run that leaves the height grid counts as incomplete.

## 5. Orbit and propellant dynamics

The specific orbital energy is $\epsilon=-\mu/(2a)$ and $\dot\epsilon=\sqrt{\mu/a}\,(F-\overline D)/m$. It follows that

$$
\dot a=2\sqrt{\frac{a^3}{\mu}}\frac{F-\overline D(a,t)}{m},\qquad
\dot m=-\frac{F}{I_{sp}g_0}
$$

Here $F$ is the applied thrust, $I_{sp}=550$ s, and $g_0=9.80665\ \text{m/s}^2$. Thrust stays constant within each 30 s step and mass decreases exactly linearly within each step. The semimajor-axis integration uses the classical RK4 weights $1,2,2,1$ and stage times $0,\Delta t/2,\Delta t/2,\Delta t$. Each stage evaluates mass at its own time. The drag-free analytical check uses $\Delta v=I_{sp}g_0\log(m_0/m_f)$ and $a_f^{-1/2}=a_0^{-1/2}-\Delta v/\sqrt\mu$.

## 6. Power and propulsion constraints

The power cycle lasts 5400 s and supplies power for $f_{\rm power}\times5400$ s. The allocation is 80 W during that window and 0 W outside it. Warmup draws 50 W for 600 s. Each burn lasts at least 900 s, followed by a 1200 s cooldown and 1800 s minimum rest. Startup requires the warmup and minimum burn to fit inside the current power window and before mission end. The actuator changes mode at most once per node. During a burn, $F\in[0.1F_{\max},F_{\max}]$, $F_{\max}=0.55$ mN, and $P=50F/F_{\max}$ W. Propellant use is $m_{\rm fuel}=\sum F\Delta t/(I_{sp}g_0)$ and energy use is $E_{\rm Wh}=\sum P\Delta t/3600$.

## 7. Main mission control

- **Periodic.** The controller adds an impulse credit of $43,200\,\overline D(a_0,t_0)$ N·s at initialization and every 43,200 s, using reference drag from the start of the historical window. A positive balance requests full thrust. Each applied impulse $F\Delta t$ reduces the balance, including when it becomes negative.
- **Hysteresis.** Request thrust if $x<-500$ m. Release the request if $x>300$ m. Otherwise keep the previous request.
- **Predictive hysteresis.** Apply the same activation rule to $x_{900}=x-900\,K\overline D$. The factor $K=2\sqrt{a^3/\mu}/m$ converts tangential force to semimajor-axis rate. Deactivation uses the current $x$. The projection holds the current drag constant over 900 s.

## 8. Shared seven-day settlement

Until the last power cycle, the controller uses $x_c=\min(x_{\rm target}+K\overline D(5400-t_{\rm open}),1000\,\text{m})$. If $x_c-x>1$ m, it requests $\overline D+(x_c-x)/(1200K)$ through `limitThrust`. The actuator, power, and minimum-burn constraints still apply.

At the start of the final 5400 s, the controller evaluates three request patterns with the same actuator model. It either requests thrust across the open window, starts the request at the latest feasible warmup time, or makes no new request. Holding drag and $K$ constant, a candidate with burn duration $t_b>0$ has amplitude $F=(\overline D\Delta t_{\rm remaining}+(x_{\rm target}-x)/K)/t_b$, clipped to the thrust bounds. Candidates are ranked by resource faults, largest service band violation, absolute terminal error, and how late the final burn occurs. The chosen request schedule stays fixed. The controller recomputes thrust amplitude at every node using current drag and remaining burn time $t_b$.

## 9. Scope and relation to earlier work

All strategies receive the same ideal semimajor axis and mass information. Predictive control uses the instantaneous MSIS drag value. These assumptions remove navigation estimation and measurement noise from the historical atmosphere experiment. The two-state EKF in the older MATLAB archive and the four-state EKF in the manuscript draft represent separate models. This Python study uses ideal navigation. NRLMSIS uses observed indices for retrospective analysis. The centered F10.7 mean and daily $A_p$ include observed values from the archive, some of which would have been unavailable at the modeled time. Real-time forecasting requires separate evaluation.

The Python settlement procedure combines the earlier MATLAB coast compensation rule with the final-window candidate search from the manuscript draft. It updates the thrust amplitude at each node in the final window. The changed settlement, initial-drag periodic reference, and ideal navigation limit direct comparisons with the earlier numerical results.

The study uses a circular, orbit-averaged model with fixed $i$ and $\Omega$. It omits out-of-plane forces, $J_2$ nodal precession, winds, changes in attitude or area, navigation errors, and actuator thermal dynamics. The default inclination of $51.6^\circ$ and RAAN of $0^\circ$ are configuration assumptions used in the absence of spacecraft ephemerides. The historical indices are observations and density is an empirical NRLMSIS estimate. The study has yet to validate density or orbit errors against independent flight or accelerometer data.

## References

- Emmert et al., NRLMSIS 2.0 model description. [DOI](https://doi.org/10.1029/2020EA001321)
- Emmert et al., NRLMSIS 2.1 and the nitric oxide extension. [DOI](https://doi.org/10.1029/2022JA030896)
- `pymsis` variables and geomagnetic history inputs. [Model API](https://swxtrec.github.io/pymsis/reference/generated/pymsis.calculate.html) · [F10.7 and ap API](https://swxtrec.github.io/pymsis/reference/generated/pymsis.utils.get_f107_ap.html)
- Matzka et al., GFZ Kp and derived indices. [Method](https://doi.org/10.1029/2020SW002641) · [Data DOI](https://doi.org/10.5880/Kp.0001)
- Greenwich mean sidereal time. [USNO](https://aa.usno.navy.mil/data/siderealtime) · [Franz and Harper](https://www2.mps.mpg.de/homes/fraenz/systems/systems3art/node10.html)
