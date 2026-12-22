### 3D Student type volatility simulation parameters

* Time series length T = 4000
* Number of observations n = 100 000
* Dimension d = 3
* Number of realizations N = 1000

Noise
* 3-dimensional, each component given by $X^{(k)}_t=\int_0^t \frac{dW^{(k)}_s}{S_k(s)},\qquad S_k(s)=\sqrt{\frac{1}{m}\sum_{i=1}^{m} Z_{i,k}^2(s)},\qquad k=1,2,3.$
* $Z(s)$ are independent stationary Ornstein-Uhlenbeck processes with parameter $\kappa = 1$
* $m=6$

Parameters
* Long term mean $b = \begin{pmatrix} 0 & 1 & 3 \end{pmatrix}$ 
* $\Theta = \begin{pmatrix} 0.5 & 0.1 & 0.2 \\ 0.1 & 0.5 & 0.1 \\ 0.2 & 0.1 & 0.5 \end{pmatrix}$
* Volatility $\sigma = \begin{pmatrix} 1 & 0 & 0 \\ 0 & 1 & 0 \\ 0 & 0 & 1 \end{pmatrix}$ 
* Covariance used in estimation: $V(t) = \frac{m}{m-2} t$
* Upper bound in integral s = 5


### 3D Poisson simulation parameters

* Time series length T = 4000
* Number of observations n = 10 000 and n = 100 000
* Dimension d = 3
* Number of realizations N = 1000

Noise
* Centered Poisson process: $N_k(t) - \lambda_k t$ (three independent components)
* Rates $\lambda = \begin{pmatrix} 0.5 & 1 & 5 \end{pmatrix}$

Parameters
* Long term mean $b = \begin{pmatrix} 0 & 1 & 3 \end{pmatrix}$ 
* $\Theta = \begin{pmatrix} 0.5 & 0.1 & 0.2 \\ 0.1 & 0.5 & 0.1 \\ 0.2 & 0.1 & 0.5 \end{pmatrix}$
* Volatility $\sigma = \begin{pmatrix} 1 & 0 & 0 \\ 0 & 1 & 0 \\ 0 & 0 & 1 \end{pmatrix}$  
* Covariance used in estimation: $V(t) = t^{2H}I$ for $H=0.5.$
* Upper bound in integral s = 5