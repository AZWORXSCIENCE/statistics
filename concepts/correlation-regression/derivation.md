# Mathematical Derivations: Correlation and Simple Linear Regression (`statistics.modeling.correlation-regression`, v0.1.0)

## 1. Cauchy–Schwarz Bound for Pearson's r (Exact Algebraic Theorem)

Let centered vectors be $u_i = x_i - \bar{x}$ and $v_i = y_i - \bar{y}$ with $S_{xx} = \sum u_i^2 > 0$ and $S_{yy} = \sum v_i^2 > 0$. By Cauchy–Schwarz, $(\sum u_i v_i)^2 \le (\sum u_i^2)(\sum v_i^2)$ with equality iff $v_i = c u_i$ for some constant $c \ne 0$, proving $-1 \le r \le 1$. Geometrically, $r = \cos\theta$, the cosine of the angle between centered vectors $\mathbf{u}$ and $\mathbf{v}$ in $\mathbb{R}^n$. $\square$

## 2. Ordinary Least Squares Derivation and Strict Convexity Verification (Exact)

**Assumptions**: Paired finite real observations $(x_1, y_1), \dots, (x_n, y_n)$ with $S_{xx} = \sum_{i=1}^n (x_i - \bar{x})^2 > 0$.

**Derivation**: Minimize $Q(b_0, b_1) = \sum_{i=1}^n (y_i - b_0 - b_1 x_i)^2$. Setting partial derivatives to zero yields the normal equations:
1. $\frac{\partial Q}{\partial b_0} = -2\sum_{i=1}^n (y_i - b_0 - b_1 x_i) = 0 \implies \sum_{i=1}^n e_i = 0 \implies \hat{\beta}_0 = \bar{y} - \hat{\beta}_1\bar{x}$.
2. $\frac{\partial Q}{\partial b_1} = -2\sum_{i=1}^n x_i(y_i - b_0 - b_1 x_i) = 0 \implies \sum_{i=1}^n x_i e_i = 0$.
3. Substituting $\hat{\beta}_0 = \bar{y} - \hat{\beta}_1\bar{x}$ into the second normal equation and using $\sum(y_i - \bar{y}) = \sum(x_i - \bar{x}) = 0$ yields $S_{xy} = \hat{\beta}_1 S_{xx}$, hence $\hat{\beta}_1 = S_{xy}/S_{xx} = r(s_y/s_x)$.
4. **Global Minimum Check**: The Hessian $H = 2\begin{pmatrix} n & \sum x_i \\ \sum x_i & \sum x_i^2 \end{pmatrix}$ satisfies $H_{11} = 2n > 0$ and $\det(H) = 4n S_{xx} > 0$, proving $Q$ is strictly convex and $(\hat{\beta}_0, \hat{\beta}_1)$ is the unique global minimizer. $\square$

## 3. Orthogonal Sum-of-Squares Decomposition and R-Squared Identity (Exact)

Expanding $y_i - \bar{y} = (\hat{y}_i - \bar{y}) + e_i$ gives $\mathrm{SST} = \mathrm{SSR} + \mathrm{SSE} + 2\sum (\hat{y}_i - \bar{y})e_i$. Since $\hat{y}_i - \bar{y} = \hat{\beta}_1(x_i - \bar{x})$, the cross-term equals $2\hat{\beta}_1(\sum x_i e_i - \bar{x}\sum e_i) = 0$ by the normal equations. Thus $\mathrm{SST} = \mathrm{SSR} + \mathrm{SSE}$ and $R^2 = \frac{\mathrm{SSR}}{\mathrm{SST}} = \frac{\hat{\beta}_1^2 S_{xx}}{S_{yy}} = \frac{S_{xy}^2}{S_{xx}S_{yy}} = r^2$. $\square$

## 4. Sampling Variances for Slope, Mean Response, and Prediction Error (Exact Under Classical LINE)

**Assumptions**: Fixed predictors $x_i$ ($S_{xx} > 0$) and $\varepsilon_i \stackrel{\text{i.i.d.}}{\sim} \mathcal{N}(0, \sigma^2)$ (unbiasedness and variance formulas require only uncorrelated zero-mean homoscedastic errors; exact $t_{n-2}$ intervals add normality). Writing $\hat{\beta}_1 = \sum w_i Y_i$ with $w_i = (x_i - \bar{x})/S_{xx}$ ($\sum w_i = 0, \sum w_i x_i = 1, \sum w_i^2 = 1/S_{xx}$) gives $E[\hat{\beta}_1] = \beta_1$, $\operatorname{Var}(\hat{\beta}_1) = \sigma^2/S_{xx}$, and $\operatorname{Cov}(\bar{Y}, \hat{\beta}_1) = 0$. Therefore:
$$\operatorname{Var}(\hat{y}_0) = \operatorname{Var}\!\bigl(\bar{Y} + \hat{\beta}_1(x_0 - \bar{x})\bigr) = \sigma^2\!\left(\frac{1}{n} + \frac{(x_0 - \bar{x})^2}{S_{xx}}\right), \qquad \operatorname{Var}(Y_{\mathrm{new}} - \hat{y}_0) = \sigma^2\!\left(1 + \frac{1}{n} + \frac{(x_0 - \bar{x})^2}{S_{xx}}\right).$$
Substituting unbiased $\mathrm{MSE} = \mathrm{SSE}/(n-2)$ for $\sigma^2$ yields the exact $t_{n-2}$ confidence and prediction intervals. $\square$
