<div align="center">

# Homework 1

**Mauro Patimo**

</div>

## Problem 0
[[MCA25-HW-1.pdf#search=PROBLEM 0|MCA25-HW-1, p.1]]
[[Handout 2.pdf#page=5|Lagrangian to Hamiltonian]]
$L = A\dot{x}^2+B\dot{y}^2+C\dot{x}\dot{y}+\frac{D}{\sqrt{x^2+y^2}}$

$p_1=\frac{\partial{L}}{\partial{\dot{x}}}=2A\dot{x}+C\dot{y}$

$p_2=\frac{\partial{L}}{\partial{\dot{y}}}=2B\dot{y}+C\dot{x}$

$$ M = \begin{bmatrix}
2A & C \\
C  & 2B
\end{bmatrix}
$$

$M^{-1}=\frac{1}{4AB-C^2}\begin{bmatrix}
2B & -C \\
-C & 2A
\end{bmatrix}$

$$H=\frac{1}{2}\begin{bmatrix}p_x & p_y \end{bmatrix}M^{-1}\begin{bmatrix}p_x \\ p_y \end{bmatrix}-\frac{D}{\sqrt{x^2+y^2}}$$

$H=\frac{1}{2(4AB-C^2)}(2Bp_x^2-2Cp_xp_+2Ap_y^2)-\frac{D}{\sqrt{x^2+y^2}}$

## Problem 1
[[MCA25-HW-1.pdf#search=PROBLEM 1|MCA25-HW-1, p.2]]
##### 1
$\mathcal{L} = \frac{1}{2}(\dot{x}^2+\dot{y}^2) + G\frac{m_1m_2}{\sqrt{x^2+y^2}}$

##### 2
$x=\zeta^2-\eta^2$ , $y=2\zeta\eta$
$\dot{x}=2\dot{\zeta}\zeta - 2\dot{\eta}{\eta}$, $\dot{y}=2\dot{\zeta}\eta+2\zeta\dot{\eta}$

$\rightarrow \mathcal{L}=\frac{1}{2}(4(\dot{\zeta}^2\zeta^2+\dot{\eta}^2\eta^2-2\dot{\zeta}\zeta\dot{\eta}\eta)+4(\dot{\zeta}^2\eta^2+\zeta^2\dot{\eta}^2+2\dot{\zeta}\zeta\dot{\eta}\eta)+G\frac{m_1m_2}{\sqrt{\zeta^4+\eta^4-2\zeta^2\eta^2+4\zeta^2\eta^2}}$

$=\frac{1}{2}(4(\dot{\zeta}^2\zeta^2+\dot{\eta}^2\eta^2+\dot{\zeta}^2\eta^2+\zeta^2\dot{\eta^2}))+G\frac{m_1m_2}{\sqrt{\zeta^4+\eta^2+2\zeta^2\eta^2}}$

$=\frac{1}{2}(4(\dot{\zeta}^2\zeta^2+\dot{\eta}^2\eta^2+\dot{\zeta}^2\eta^2+\zeta^2\dot{\eta^2}))+G\frac{m_1m_2}{\zeta^2+\eta^2}$

##### 3
$p_\eta=\frac{\partial{\mathcal{L}}}{\partial{\dot{\eta}}}=2(2\dot{\eta}\eta^2+2\zeta^2\dot{\eta})$

$\rightarrow p_\eta=4\dot{\eta}\eta^2+4\zeta^2\dot{\eta}$

$\rightarrow p_\eta=4\dot{\eta}(\eta^2+\zeta^2)$

$\rightarrow \dot{\eta}=\frac{p_\eta}{4(\eta^2+\zeta^2)}$

$p_\zeta=\frac{\partial{\mathcal{L}}}{\partial{\dot{\zeta}}}=2(2\dot{\zeta}\zeta^2+2\dot{\zeta}\eta^2)$

$\rightarrow p_\zeta=4\dot{\zeta}(\zeta^2+\eta^2)$

$\rightarrow \dot{\zeta}=\frac{p_\zeta}{4(\zeta^2+\eta^2)}$

$\rightarrow H = \frac{p_\zeta^2}{4(\eta^2+\zeta^2)} + \frac{p_\eta^2}{4(\eta^2+\zeta^2)} - \mathcal{L}$

$\mathcal{L}=2(\dot{\zeta}^2\zeta^2+\dot{\eta}^2\eta^2+\dot{\zeta}^2\eta^2+\zeta^2\dot{\eta^2})+G\frac{m_1m_2}{\zeta^2+\eta^2}=2((\frac{p_\zeta}{4(\zeta^2+\eta^2)})^2\zeta^2+(\frac{p_\eta}{4(\eta^2+\zeta^2)})^2\eta^2+(\frac{p_\zeta}{4(\zeta^2+\eta^2)})^2\eta^2+\zeta^2(\frac{p_\eta}{4(\eta^2+\zeta^2)})^2)$

$C=4(\eta^2+\zeta^2)$

$\rightarrow H = \frac{p_\zeta^2}{C} + \frac{p_\eta^2}{C} - 2((\frac{p_\zeta\zeta}{C})^2+(\frac{p_\eta\eta}{C})^2+(\frac{p_\zeta\eta}{C})^2+(\frac{p_\eta\zeta}{C})^2)-4G\frac{m_1m_2}{C}$

$H=\frac{p_\zeta^2}{C} + \frac{p_\eta^2}{C} - \frac{1}{2C}(p_\zeta^2+p_\eta^2)-4G\frac{m_1m_2}{C}$

##### 4
$H=\frac{p_\zeta^2+p_\eta^2}{C}-4G\frac{m_1m_2}{C}$


##### 5


## Problem 2
[[MCA25-HW-1.pdf#search=PROBLEM 2|MCA25-HW-1, p.3]]

## Problem 3
[[MCA25-HW-1.pdf#search=PROBLEM 3|MCA25-HW-1, p.4]]

$H = \frac{1}{2} (p_x^2 + p_y^2) + yp_x − xp_y − 3x^2 + \frac{1}{2}y^2$
##### 1
[[MCA25_ Lecture 4.pdf#page=5|MCA25_ Lecture 4, p.5]]
$x=\frac{1}{2}(\zeta^2-\eta^2)$, $y=\zeta\eta$
$\dot{x}=\dot{\zeta}\zeta-\dot{\eta}\eta$, $\dot{y}=\dot{\zeta}\eta+\zeta\dot{\eta}$
$\rightarrow H=\frac{1}{2}(p_x^2+p_y^2)+p_x\zeta\eta-\frac{1}{2}(\zeta^2-\eta^2)p_y-\frac{3}{4}(\zeta^2-\eta^2)^2+\frac{1}{2}\zeta^2\eta^2$
$\dot{x}=\frac{\partial{H}}{\partial{p_x}}=p_x+\zeta\eta$
$\rightarrow p_x=\dot{x}-\zeta\eta$
$\rightarrow p_x=\dot{\zeta}\zeta-\dot{\eta}\eta - \zeta\eta$
$\dot{y}=\frac{\partial{H}}{\partial{p_y}}=p_y-\frac{1}{2}(\zeta^2-\eta^2)$
$\rightarrow p_y=\dot{y}-\frac{1}{2}(\zeta^2-\eta^2)$
$\rightarrow p_y=\dot{\zeta}\eta+\zeta\dot{\eta} - \frac{1}{2}(\zeta^2-\eta^2)$

$H=\frac{1}{2}((\dot{\zeta}\zeta-\dot{\eta}\eta - \zeta\eta)^2+(\dot{\zeta}\eta+\zeta\dot{\eta} - \frac{1}{2}(\zeta^2-\eta^2))^2)-(\dot{\zeta}\zeta-\dot{\eta}\eta - \zeta\eta)\zeta\eta-\frac{1}{2}(\zeta^2-\eta^2)(\dot{\zeta}\eta+\zeta\dot{\eta} - \frac{1}{2}(\zeta^2-\eta^2))-\frac{3}{4}(\zeta^2\eta^2)^2+\frac{1}{2}\zeta^2\eta^2$


## Problem 4
[[MCA25-HW-1.pdf#search=PROBLEM 4|MCA25-HW-1, p.5]]

## Problem 5
[[MCA25-HW-1.pdf#search=PROBLEM 5|MCA25-HW-1, p.6]]

