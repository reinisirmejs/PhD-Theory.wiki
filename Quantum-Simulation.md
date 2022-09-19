\usepackage{amsmath}
This page contains all the info about the various quantum simulation projects.

# Review of Trotterization

One of the most anticipated applications of quantum computing is the quantum simulation of physical systems. In many areas of physics like lattice gauge field theories, many body physics, and quantum chemistry, simulating the evolution and properties of these systems is hard and exponentially long with classical algorithms. This is partly because, to even describe a system of $N$ degrees of freedom we need an exponentially in $N$ large Hamiltonian. On a quantum computer this can be avoided by encoding these degrees of freedom into qubits. Once the initial state is encoded into the quantum device, the simulation can be done by applying the unitary time evolution operator $U(t) = \exp(-iHt)$. In general, implementing such an operator is hard, but it can be approximately done with the Suzuki-Trotter decomposition. Further in this section I will cover the various Suzuki-Trotter decompositions and their associated errors.

Suzuki-Trotter product formulas are a convenient way to decompose a unitary evolution of a general Hermitian matrix to implement real time evolution.
These product formulas are by far the simplest way to encode the operator $U(t)$ and realize the real time evolution on a quantum computer. Other methods that have been proposed to implement the operator $U(t)$ include qubitization, Truncated taylor series and quantum signal processing \cite{Low2019a,Berry2015}. However, these methods require ancillas and assume access to quantum oracles that encode Hamiltonian, making them inaccessible for the near term devices.

The main appeal of these methods has been that they achieve an optimal asymptotic scaling in all of the parameters $\mathcal{O}(Nt/poly(\log(t/\epsilon)))$. However, recent analysis of the Trotter formulae have shown that the much simpler product formulas can actually match the performance of these sophisticated methods \cite{Childs2018}.
Especially in the NISQ era, when the main concern of the algorithm is the exact gate count needed, not the asymptotic scaling, the product formulas provide the advantage due to their simplicity and lower gate count.

## The Suzuki-Trotter formulas

When performing quantum simulation one wants to implement the unitary time evolution of Hamiltonian $H$:

$$
\begin{align}
    U(t) = \exp(-iHt)
\end{align}
$$

up to an adjustable error $\epsilon$.  One way how to come up with an efficient implementation of this unitary is by using Suzuki-Trotter decomposition.

Any Hamiltonian can be expressed as a sum of terms:

$$
\begin{equation*}
    H = \sum_{i = 1}^M H_i
\end{equation*}
$$

Here each term $H_i$ may consist of multiple commuting summands, but different $H_i$ do not commute with themselves. 
To minimize the error associated with Suzuki-Trotter decomposition, the time evolution can be split into $r$ steps such that $t =r \delta$:

$$
\begin{equation*}
    U(t) = (\exp(-iH\delta))^r = U(\delta)^r
\end{equation*}
$$

Now the full evolution can be approximated with Suzuki-Trotter formulas, where the first order formula is given by:

$$
\begin{equation*}
        \mathcal{V}(\delta) = \prod_{i = 1}^M \exp(-iH_i \delta)
\end{equation*}
$$

which has an associated error:

$$
\begin{equation*}
    \epsilon = \norm{U(t) - \mathcal{V}(t)} \le \norm{U(\delta)^r - \mathcal{V}(\delta)^r} \le r\norm{U(\delta) - \mathcal{V}(\delta)} = \mathcal{O}(r\delta^2) = \mathcal{O}(t^2/r)
\end{equation*}
$$

A higher precission can be obtained by using higher order Trotter formulae. The second order Trotter formula is given by:

$$
\begin{equation*}
    \mathcal{V}_2(\delta) = \prod_{i = 1}^M \exp(-iH_i\delta/2)\prod_{i = M}^1\exp(-iH_i\delta/2)
\end{equation*}
$$

which has first corrections of the form $\mathcal{O}(\delta^3)$ and the higher $2k$ order formulae are constucted as:

$$
\begin{equation*}
    \mathcal{V}_{2k}(\delta) = \mathcal{V}_{2k-2}(a_k\delta)^2 \mathcal{V}_{2k-2}((1-4a_k)\delta) \mathcal{V}_{2k-2}(a_k\delta)^2
\end{equation*}
$$

where $a_k = 1/(4-4^{1/(2k-1)})$ and the $2k$-order formula satisfies:

$$
\begin{equation*}
    \mathcal{V}_{2k}(\delta) = U(\delta) + \mathcal{O}(\delta^{2k+1})
\end{equation*}
$$

## The intrinsic Trotter errors

The analytic Trotter errors have been well researched. In \cite{Childs2021} they show that for the first order Trotter formulae, the tight commutator error bound is given by:

$$
\begin{equation*}
    ||U(t)-\mathcal{V}(t)|| \le \frac{t^2}{2}\sum_{i = 1}^{M}||\sum_{j = i+1}^M [H_i,H_j]||
\end{equation*}
$$

The proof of this can be constructed as follows. Assume that the Hamiltonian $H = A+B$ where $A$ and $B$ do not commute. The first order Trotter formula is given by $\mathcal{V}(t) = \exp(-iAt)\exp(-iBt)$. Now consider:

$$
\begin{align*}
    i\partial_t \mathcal{V}(t)& = (A\exp(-iAt)\exp(-iBt)+ \exp(-iAt)B\exp(-iBt)) \\&= (A+B)\exp(-iAt)\exp(-iBt) +[\exp(-iAt),B]\exp(-iBt)
\end{align*}
$$

where $\mathcal{V}(0) = 1$. By using the variation of constants (Duhamel's principle):

$$
\begin{align*}
    \mathcal{V}(t) &= U(t) -i\int_{0}^t \exp(-iH(t-s))[\exp(-iAt),B]\exp(-iBt) ds
\end{align*}
$$

and the error can be bounded as:

$$
\begin{equation*}
    \norm{U(t)-\mathcal{V}(t)} \le \int_{0}^t \norm{[\exp(-iAs), B]} ds
\end{equation*}
$$

To evaluate the commutator introduce $G(t) = [\exp(-iAt),B]\exp(iAt)$ such that:

$$
\begin{align*}
   i\partial_t G(t) &= \exp(-iAt)[A, B]\exp(iAt) \\
  \norm{\comm[\exp(-iAt),B]} &= \norm{G(t)} \le \norm{[A,B]}t
\end{align*}
$$

and thus:

$$
\begin{equation*}
    \norm{U(t)-\mathcal{V}(t)} \le \frac{t^2}{2}\norm{[A,B]}
\end{equation*}
$$

To generalize it to a Hamiltonian of $M$ summands $H = \sum_{i=1}^M H_i$ we make use of the triangle inequality:

$$
\begin{align*}
    &\norm{U(t)-\mathcal{V}(t)} = \norm{\exp(-i\sum_{i=1}^M H_i)-\prod_{i=1}^M \exp(-iH_it)}\\
    &\le \sum_{j=1}^M\norm{(\prod_{l = 1}^{j-1}\exp(-itH_l))\exp(-it\sum_{i=j}^MH_i)-(\prod_{l = 1}^{j}\exp(-itH_l))\exp(-it\sum_{i=j+1}^MH_j)}\\
    &\le \frac{t^2}{2} \sum_{j=1}^M \norm{[\sum_{i=j+1}^M H_i,H_j]}
\end{align*}
$$

Similarly, the errors can be bounded for higher order Trotter formulas using nested commutators \cite{Childs2021}. In their paper they showed that for a general p-order Trotter formula, the additive error can be bounded as:

$$
\begin{equation*}
    \norm{U(t)-\mathcal{V}_p(t)} = \mathcal{O}(\alpha_{comm} t^{p+1})
\end{equation*}
$$

where $\alpha_{comm}$ is the sum of the nested commutators:

$$
\begin{equation*}
    \alpha_{comm} = \sum_{\gamma_1, \gamma_2, \dots , \gamma_{p+1} = 1}^\Gamma \norm{[H_{\gamma_{p+1}},\dots [H_{\gamma_2},H_{\gamma_1}}]]
\end{equation*}
$$

\subsection{The actual tightness of the bounds}

These Suzuki-Trotter bounds have continuously been improved and generalized to a bigger range of Hamiltonians \cite{Childs2019b,Childs2021}. In spite of that, it is observed that for Hamiltonians of physical interest, the actual error scaling is more favourable than these established Trotter bounds would suggest \cite{Childs2021,Bausch2020}. The appearance of this infavourable Trotter scaling lead to the development of more sophisticated time evolution algorithms like Qubitization and Truncated Taylor series approaches  \cite{Low2019a,Berry2015}. The Qubitization approach exploits Quantum Signal processing, uses ancilla qubits, and assumes access to an oracle that would allow to encode the Hamiltonian of interest. The truncated Taylor series method works for Hamiltonians with terms that are unitary (e.g. any term that is a product of Pauli matrices). The time evolution operator of this method is expanded in its Taylor series, and the sum of the unitaries $U = \sum_{j}\alpha_j V_j$ is implemented. Similarly, the Truncated Taylor series approach also uses ancilla qubits and assumes access to an oracle defining the Hamiltonian. The requirements make both methods unfeasible in the NISQ setting. While both methods achieve an optimal asymptotic scaling in the simulation parameters, in practice it has been observed that the product formulas actually outperform them on small systems and exhibit very similar asymptotic scaling. It was observed in \cite{Childs2018} that the product formula approach uses fewer qubits and 2-qubit gates than Taylor Series and Qunatum Signal Processing methods. This makes the product formulas not only more suitable for NISQ Hamiltonian simulations, but perhaps also for the simulations in the fault-tolerant setting.

\subsection{The effect on the Trotterization of noise}

The effect of the analytic error from Trotterization on the time evolution operator has been well researched, even if the bounds still tend to overestimate the error. Another type of error that has to be accounted for, especially in the NISQ setting, is the effect of the noisy hardware on the time evolution. The effect of the noise in the Trotterized circuits has received relatively much less attention than the analytical errors. For the near-term simulations the noise and gate imperfections will be the main factors that will constrain the depth of the circuit that can be implemented, which in turn limits the simulatable system sizes and the accuracy. As far as I am aware, this effect was last studied in \cite{Knee2015}. In this article, the Trotterization with added noise is modelled.

Let $U(t)$ be the time evolution operators, $\mathcal{V}(t)$ the Trotterized operator, and $\mathcal{E}(t)$ the Trotterized operator with the noise. 
By using triangle inequality this error can be bound as:
\begin{equation*}
    \norm{U(\delta)-\mathcal{E}(\delta)}\le \norm{U(\delta)-\mathcal{V}(\delta)}+\norm{\mathcal{V}(\delta)-\mathcal{E}(\delta)}
\end{equation*}
The first term in the equation is the analytic Trotter error that was studied in the previous section, and the second term is due to the hardware noise. Due to the nature of stochastic, random noise, the second term can be assumed to be constant. Now, if the Trotterization is performed for $r$ steps, the error for $p^{th}$ order formula is:

\begin{equation*}
    \norm{U(t)-\mathcal{E}^r(\delta)}\le r\mathcal{C}\delta^{p+1}+r\mathcal{D} =
    \mathcal{C}\frac{t^{p+1}}{r^p}+r\mathcal{D}
\end{equation*}
This allows to calculate the optimal amount of time steps:
\begin{equation*}
    r^* = \left(\frac{\mathcal{D}}{p\mathcal{C}t^{p+1}}\right)^{1/{p+1}}
\end{equation*}

In \cite{Knee2015} a various ways of modelling noise were discussed that allow to estimate the constant $\mathcal{D}$.

As far as I know, more complicated analysis of noisy circuits has not been done that would allow to estimate the maximum depth of the Trotterized circuit.

\subsection{Variational Trotterization methods}

The main limitation to the near term quantum devices is the possible executable circuit depth. A good way how to circumvent this is by using the variational quantum algorithms. In these algorithms, a quantum ansatz $\ket{\Psi(\bm{\theta})} = U(\bm{\theta})\ket{\Psi_0}$ is introduced.The variational parameters $\bm{\theta}$ are optimized by running the quantum circuit multiple times and performing a classical optimization of these parameters based on some cost function $C(\bm{\theta})$. Variational algrithms like QAOA have had success in solving the ground states of a many body system and tacklig optimization problems like MAX-CUT \cite{Farhi2014}.

Furthermore, quantum variational methods can also be used to parameterize the Trotterized circuits and decrease the depth needed to execute time evolution.

\subsubsection{Projected Variational Quantum Dynamics}

The idea of projected variational quantum dynamics (p-VQD) \cite{Barison2021} is to variatioanlly optimize each Trotter step by calculating the overlap of the Trotterized and the variational circuit using a SWAP test and iteratively continue doing it for all steps of the time evolution.

The same idea was proposed by Ignacio in one of our meetings. The algorithm works as follows:
\begin{enumerate}
    \item Start with a state $\ket{\Psi(t)}$, that can be efficiently prepared and a time evolution operator $\mathcal{U}(\vec{\theta})$ to be optimized with respect to real time evolution $U(t)$, where $\vec{\theta}$ is a vector of variational parameters 
    \item Apply a Troterized time evolution for a timestep $\delta t$ such that $\ket{\Psi(t+\delta t)} = \exp(-iH\delta t)\ket{\Psi(t)}$.
    \item Express the evolved wavefunction with the variational operator: $\ket{\Psi(t+\delta t)} = \mathcal{U(\vec{\theta})}\ket{\Psi(t)}$. Set the cost function $C(\theta) = \norm{\exp(-iH\delta t)\ket{\Psi(t)}-\mathcal{U(\vec{\theta})}\ket{\Psi(t)}}_{op}$ that we want to minimize with respect to $\vec{\theta}$.
    \item The cost function minimization process is performed using a SWAP test, that allows to calculate the overlap $\abs{\bra{\Psi(t)}\exp(iH\delta t)\mathcal{U(\vec{\theta})}\ket{\Psi(t)}}^2$ and maximize it.
    \item Once the optimization is performed we can use the variational operator $\mathcal{U(\vec{\theta})}$ to prepare the state $\ket{\Psi(t+ \delta t)}$ and repeat the steps 1-4 to find the variational operator for the subsequent timesteps
    \item Further optimization and reduction in the gate count can be performed by combining two variational steps into one using the same procedure as outlined above.
\end{enumerate}

\subsubsection{Variational Fast Forwarding}

Variational Fast Forwarding \cite{Cirstoiu} works in a similar way to p-VQD, except for using a more specific ansatz. The ansatz is given by $U(\delta) = W^\dagger(\bm{\gamma})D(\bm{\theta},\delta)W(\bm{\gamma})$ where $W(\bm{\gamma})$ is responsible for diagonalizing the single Trotter step operator $\mathcal{V}(\delta)$ and $D(\bm{\theta},\delta)$ gives its diagonal elements. Once the diagonalization has been performed, the full time evolution can be executed as:
\begin{equation*}
    \mathcal{V}(t) = W^\dagger(\bm{\gamma})D^r(\bm{\theta},\delta)W(\bm{\gamma})
\end{equation*}

One can argue however, that finding the diagonal form of the Trotterized time evolution operator is just as difficult as diagonalising the Hamiltonian itself.

\subsubsection{Variational Oprimization for large quantum systems}

The last 2 methods have covered the use of variational optimization in the temporal domain. A similar idea can be used to variationaly parametrize the spatial domain which is introduced in \cite{Mansuroglu2021}. This algorithm exploits the translational invariance of the system, and reflects it in the parametrized circuit. The idea is to parametrize the time evolution operator for a small system of the same Hamiltonian and then "glue" multiple copies of this time evolution operator together to evolve a larger system. The algorithm works as follows:
\begin{enumerate}
    \item Start with a small system of the given Hamiltonian and variationaly optimize the ansatz $U_{var}(\bm{\theta})$ for the entire time evolution. Note that by selecting all $\theta_{i,j} = 2\delta$ we recover the first order Trotter formulae.
    \begin{equation*}
        U_{var}(\theta_{i,j}) = \prod_{j=1}^r \left(\prod_{i=1}^l \exp(-i\frac{\theta_{i,j}}{2}  H_i) \right)
    \end{equation*}
    \item The optimization can be done by calculating the overlap of a perhaps finer Trotter methods or using p-VQD. In the article \cite{Mansuroglu2021} they use Frobenius norm as the cost function between the variatioanl and 'exact' time evolutions, although the spectral norm might be a better indicator of a good approximation.
    \item For a translationaly invariant Hamiltonian in 1D, having found the time evolution operator for a system of $N$ sites, it can be generalized to $kN$ sites by "glueing" together the variational time evolution operators:
    \begin{equation*}
        U_{var}(\theta_{i,j}) = \prod_{j=1}^r \left(\prod_{i=1}^{kl} \exp(-i\theta_{i\mod{N},j} H_i) \right)
    \end{equation*}
    \item This procedure can be straightforwardly generalized to higher dimensions and periodic boundary conditions \cite{Mansuroglu2021}
\end{enumerate}
$$