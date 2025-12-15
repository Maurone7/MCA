### 1

#### a

$$
X=x\cos{t}-y\sin{t}
$$

$$
Y=x\sin{t}+y\sin{t}
$$

$$\begin{bmatrix}
  X \\
  Y
\end{bmatrix}
=
\begin{bmatrix}
  \cos{t} & \sin{t} \\
  \sin{t} & \cos{t}
\end{bmatrix}

\begin{bmatrix}
  x \\
  x
\end{bmatrix}
$$

$\rightarrow$

&bmatrix 2x1
$$
\begin{bmatrix}
  a \\
  y
\end{bmatrix}
=
\begin{bmatrix}
  \cos{t} & \sin{t} \\
  -\sin{t} & \cos{t}
\end{bmatrix}
\begin{bmatrix}
  X \\
  Y
\end{bmatrix}
$$

$\frac{\partial{F_2}}{\partial{q}}=P$
$\frac{\partial{F_2}}{\partial{p}}=Q$

$\rightarrow$
$F_{2x}=P_x(x\cos{t}-y\sin{t})$
$F_{2y}=P_y(x\sin{t}+y\cos{t}$

$P_x=\frac{\partial{F}}{\partial{x}}=P_x\cos{t}+P_y\sin{t}$
$P_y=\frac{\partial{F}}{\partial{y}}=-P_x\sin{t}+P_y\cos{t}$

#### b
X=L, Y=L+G, Z=L+G+H, P=[X,Y,Z], Q=[z,y,z]

&bmatrix 3x1
$$
\begin{bmatrix}
  X \\
  Y \\
  Z
\end{bmatrix}=
\begin{bmatrix}
  1 & 0 & 0 \\
  1 & 1 & 0 \\
  1 & 1 & 1
\end{bmatrix}
\begin{bmatrix}
  L \\
  G \\
  H
\end{bmatrix}
$$

$P=\frac{\partial{F}}{\partial{q}}$
$Q=\frac{\partial{F}}{\partial{p}}$

$F_L=lX$
$F_G=g(Y-X)$
$F_H=h(Z-Y)$

$F=F_L+F_G+F_H$

$x=\frac{\partial{F}}{\partial{X}}=l-G$
$y=\frac{\partial{F}}{\partial{Y}}=G-h$
$z=\frac{\partial{F}}{\partial{Z}}=h$

### 2
$$
a_{JL}=-\frac{3}{2}J_2\frac{\mu}{p^2}\frac{Re^2}{p^2}
\begin{bmatrix}
  (1-5\frac{z^2}{p^2})\frac{x}{r}\\
  (1-5\frac{z^2}{p^2})\frac{y}{r} \\
  (1-5\frac{z^2}{p^2})\frac{z}{r}
\end{bmatrix}
$$

$a_0=13000km$
$e_0=0.2$
$I_0=20\deg$
$\omega=45\deg$
$\Omega=25\deg$
$f_0=15\deg$
$Re=6378km$
$\mu=3.9e5km^3/s^2$
$J_2=0.001083$


!![[HW2_Ex2_Fig1.png]]
!![[HW2_Ex2_Fig2.png]]
!![[HW2_Ex2_Fig3.png]]

### 3
$$\frac{dM_R}{dt}=\frac{2}{\partial{a}}\frac{\partial{R}}{\partial{a}}-\frac{(1-e^2}{a^2\partial{e}}\frac{\partial{R}}{\partial{e}}$$
$$R_Z=-\frac{\mu R_e^2J_2}{2r^3}(3\cos^2{\theta}-1)$$
$$<R>=-\frac{J_2\mu R_z^2}{4a^3(1-e^2)^{3/2}}(1-3\cos^2{i})$$
$$\frac{\partial{R}}{\partial{a}}=a^{-3}\left(-\frac{J_2\mu R_2^2}{4(1-e^2)^{3/2}} \right)(1-3\cos^2{i})$$
$$\frac{\partial{R}}{\partial{e}}=-\frac{3eJ_2\mu R_Z^2}{4a^3(a-e^2)^{5/2}}(1-3\cos^2{i})$$

$$
\frac{\partial{M_0}}{\partial{t}}=\frac{2}{na}\frac{3J_2\mu R_c^2}{4a^2(1-e^2)^{3/2}}(1-3\cos^2{i})+\frac{1-e^2}{na^2e}\frac{3eJ_2\mu R_c^2}{4a^3(1-e^2)^{3/2}}(1-3\cos^2{i}
$$
$$
=2\frac{3J_2\mu R_c^2}{4na^2(1-e^2)^{3/2}}(1-3\cos^2{i})+\frac{3J_2\mu R_c^2}{4na^5(1-e^2)^{3/2}}(1-3\cos^2{i})
$$

$$
\frac{dM_O}{dt}=\frac{9J_2\mu R_C^2}{4na^5(1-e^2)^{3/2}}(1-3\cos^2{i})
$$

$$
n_M=N+\frac{9J_2\mu R_C^2}{4na^5(1-e^2)^{3/2}}(1-3\cos^2{i})
$$

$$
T_p=\frac{2\pi}{n+\frac{9J_2\mu R_c^2}{4na^5(1-e^2)^{3/2}}(1-3\cos^2{i})}
$$

### 4
$L=\sqrt{\mu a}, \quad G=L\sqrt{1-e^2}, \quad H=G\cos{I}, \quad L=M_O, \quad g=\omega, \quad h=\Omega$


$$
q=
% &bmatrix 3x1
\begin{bmatrix}
  l \\
  g \\
  h
\end{bmatrix}
$$


$$
P=
% &bmatrix 3x1
\begin{bmatrix}
  L \\
  G\\
  H
\end{bmatrix}
$$

$$
\dot{q}=\frac{\partial{H}}{\partial{P}}
$$

$$
\dot{P}=-\frac{\partial{H}}{\partial{q}}
$$

$$
H=\frac{mu^4R_c^2J_2}{2L^3G^3}\left(\frac{1}{2}-\frac{3H^2}{2G^2}\right)-\frac{5\mu^6 R_c^4J_4}{4L^5G^5}\left(1-\frac{L^2}{G^2}\right)\left(1-8\frac{H^2}{G^2}+2\frac{H^4}{G^4}\right)\cos{2g}
$$

$$
H=\frac{A}{G^3}\left(\frac{1}{2}-\frac{3H^2}{2G^2}\right)-\frac{B}{G^5}\left(1-\frac{L^2}{G^2}\right)\left(1-8\frac{H^2}{G^2}+2\frac{H^4}{G^4}\right)\cos{2g}
$$

$$
\frac{\partial{H}}{\partial{G}}=-\frac{3A}{G^4}\left(\frac{1}{2}-\frac{3}{2}\cos^2{I}\right)-\left(-\frac{5B}{G^6}+\frac{7BL^2}{G^8}\right)\left(1-8\cos^2{I}+7\cos^4{I}\right)\cos{2g}
$$

$I=\cos^{-1}\sqrt{\frac{\pi}{5}} \rightarrow cos^2{I}=1/5$

$\dot{g}=-\frac{3A}{5G^4}-\frac{8}{25}\cos{2g} \left( \frac{5B}{G^6}+\frac{2BL^2}{G^8} \right)$

$-\frac{dH}{dg}=\left(\frac{B}{G^5}-\frac{BL^2}{G^7}\right) \left(1-8\cos^2{I}+7\cos^4{I} \right)sin{2g}$

$\dot{G}=\frac{8}{25}\left(\frac{B}{G^5}-\frac{BL^2}{G^7}\right)\sin{2g} \therefore \text{if} \quad g=0 \lor \frac{\pi}{2} \lor \pi \lor \frac{3\pi}{2} \rightarrow  \dot{G}=0$

$\rightarrow$ 4 equilibrium points

Let $g=g_0+\delta{g}$, $G=G_0+\delta G$

$$
\frac{d\dot{g}}{dg}=\frac{8}{25}\sin{2g}\left( \frac{5B}{G^6}+\frac{2BL^2}{G^8}\right)
$$

$$
\frac{d\dot{g}}{dG}=\frac{12A}{5G^5}+\frac{8}{25}\cos{2g}\left(\frac{30B}{G^7}+\frac{56BL^2}{G^8} \right)
$$

$$
\frac{d\dot{G}}{dg}=\frac{8}{25}\cos{2g}\left(\frac{B}{G^5}+\frac{BL^2}{G^7}\right)
$$

$$
\frac{d\dot{G}}{d{G}}=\frac{8}{25}\sin{2g}\left(-\frac{5B}{G^6}+\frac{7BL^2}{G^5}\right)
$$

$$
\delta \dot{g}=\left(\frac{12A}{5G^5}+\frac{8}{25}\cos{2g} \left(\frac{30B}{G^7}+\frac{56BL^2}{G^8} \right)\right)_{g_0,G_0}\delta G+\left(\frac{8}{25}\sin{2g}\left(\frac{5B}{G^6}+\frac{2BL^2}{G^8} \right)\right)_{g_0,G_0}\delta g
$$

$$
\delta \dot{G}=\left(\frac{8}{25}\left(-\frac{5B}{G^6}+\frac{7BL^2}{G^5}\right) 
sin{2g}\right)_{g_0,G_0}\delta G+\left(\frac{8}{25}\left(\frac{B}{G^5}-\frac{BL^2}{G^7}\right)\cos{2g}\right)_{g_0, G_0}\delta g
$$

$$
\delta \dot{g}=\left(\frac{12A}{5G^5}+\frac{8}{25}\cos{2g} \left(\frac{30B}{G^7}+\frac{56BL^2}{G^8} \right)\right)\delta G
$$

$$
\delta \dot{G}=\left(\frac{8}{25}\left(\frac{B}{G^5}-\frac{BL^2}{G^7}\right)\cos{2g}\right)\delta g
$$

$$
\frac{\partial^2{H}}{\partial{g}^2}=-\frac{5\mu^6R_e^4J_4}{2L^5G^5}\left(1-\frac{L^2}{G^2} \right)\left(1-8\frac{H^2}{G^2}+7\frac{H^4}{G^4} \right)\cos{2g}
$$

$g_0=90˚ \quad \lor \quad g=270˚ \rightarrow Stable $
$g_0=0˚ \quad \lor \quad g=180˚ \rightarrow Unstable $

Wikipedia says the argument of perigee is in fact 270˚

### 5
$\phi=\Omega-\omega_e t$
$\cos{\theta}=\sin{i}\sin{u}$
Since $i=90˚\rightarrow \cos{\theta}=\sin{(\omega+f)}\approx\sin{(\omega+M)}$

$$
V_{44}=\frac{\mu R^4}{r^5}P_4^4(\cos{\theta})[C_{44}\cos{4\phi}+S_{44}\sin{4\phi}]
$$

$P_4^4(\sin{\theta})=105\sin^4\theta$

$$
V_{44}=\frac{\mu R^4}{r^5}105\sin^4{\theta}[C_{44}\cos{4\phi}+S_{44}\sin{4\phi}]
$$

$$
C_{44}\cos{4\phi}+S_{44}\sin{4\phi}=D_{44}\sin{(4\phi +\delta_{44})}
$$

$$
D_{44}=\sqrt{C_{44}^2+S_{44}^2}, \quad \delta_{44}=\frac{C_{44}}{S_{44}}
$$

$\phi=\Omega-\omega_et$
$\sin{\theta}=\sin(\omega+M)$

$$
V_{44}=\frac{\mu R^4}{r^5}105\sin^4(\omega+M) D_{44}\sin(4\Omega-4\omega_et+\delta_{44})
$$

$\dot{\Omega}\approx 0$

$4\omega_e\approx kn$

12h orbit $\rightarrow$ $w_e= \frac{2\pi}{24rad/hr}$

$\rightarrow \frac{n}{w_e}=2:1$

$L=\sqrt{\mu a}$

$l=M$

$G=L\sqrt{1-e^2}$

$g=\omega$

$H=G\cos{i}$

$h=\Omega$

$\psi=4h-4\omega_et$

$H=-\frac{\mu^2}{2L^2}+V_{44}$

$\dot{\psi}=0$

m=4

4 Satellites per plane