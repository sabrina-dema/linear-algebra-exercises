# 02. Gaussian Elimination & Gauss-Jordan Method

Structured lecture notes, elementary row operation rules, and step-by-step solved exercises covering **Section 1.2 (Gaussian Elimination & Gauss-Jordan Method)** and the corresponding exercises from **Section 1.4** (*Linear Algebra — Data Science & Computational Engineering*).

---

## 1. Elementary Row & Column Operations

To solve a system of $m$ linear equations in $n$ unknowns over a field $F$, we apply **elementary row operations** to its augmented matrix $(A \mid b)$, preserving the exact solution set (producing equivalent systems denoted by $\sim$):

| Operation | Equation Notation | Matrix Row Notation | Description |
| :--- | :--- | :--- | :--- |
| **TR1 (Swap)** | $E_i \leftrightarrow E_j$ | $R_i \leftrightarrow R_j$ | Interchange row $i$ and row $j$ |
| **TR2 (Scale)** | $E_i \to \alpha E_i$ ($\alpha \neq 0$) | $R_i \to c R_i$ ($c \neq 0$) | Multiply row $i$ by a non-zero scalar |
| **TR3 (Pivot)** | $E_j \to E_j + \alpha E_i$ | $R_j \to R_j + c R_i$ | Add a scalar multiple of row $i$ to row $j$ |
| **Column Swap** | — | $C_i \leftrightarrow C_j$ | Interchange column $i$ and column $j$ *(requires swapping the corresponding variable indices at the end)* |

### Proof of Equivalence for TR3
Suppose $(k_1, \dots, k_n)$ is a solution of the original system $(S)$. Then $a_{i1}k_1 + \dots + a_{in}k_n = b_i$ and $a_{j1}k_1 + \dots + a_{jn}k_n = b_j$. Multiplying the $i$-th equality by $\alpha$ and adding it to the $j$-th equality yields:

$$(a_{j1} + \alpha a_{i1})k_1 + \cdots + (a_{jn} + \alpha a_{in})k_n = b_j + \alpha b_i$$

Thus $(k_1, \dots, k_n)$ satisfies the transformed system $(S')$. Conversely, subtracting $\alpha$ times the $i$-th equation from the $j$-th equation in $(S')$ recovers $(S)$, proving both systems share the exact same solution set.

---

## 2. Row Echelon Form & Classification of Solutions

Applying **Gaussian Elimination** reduces the augmented matrix to **row echelon form**, corresponding to a staircase system of $s$ non-zero equations ($s \le m$) with leading non-zero pivots $c_{11}, c_{22}, \dots, c_{ss} \neq 0$:

$$\begin{cases} c_{11}x_1 + c_{12}x_2 + \cdots + c_{1s}x_s + \cdots + c_{1n}x_n = d_1 \\\\ c_{22}x_2 + \cdots + c_{2s}x_s + \cdots + c_{2n}x_n = d_2 \\\\ \quad \ddots \\\\ c_{ss}x_s + \cdots + c_{sn}x_n = d_s \end{cases}$$

1. **Inconsistent System (No Solution):** Occurs if a row reduces to $(0 \quad 0 \quad \cdots \quad 0 \mid d)$ with $d \neq 0$.
2. **Consistent & Determined ($s = n$):** The system takes triangular form with a **unique solution** obtained via back-substitution.
3. **Consistent & Undetermined ($s < n$):** The system has **infinitely many solutions** (over infinite fields like $\mathbb{R}$):
   * **Leading (Pivot) Variables:** $x_1, \dots, x_s$ (solved in terms of the free variables).
   * **Free Variables:** The remaining $n - s$ unknowns, assigned arbitrary parameters from $F$.
   * *Corollary:* Any consistent linear system with fewer equations than unknowns ($m < n$) is necessarily **undetermined**.

### The Gauss-Jordan Method
Instead of stopping at row echelon form and using back-substitution, **Gauss-Jordan Elimination** continues eliminating entries **above** each leading pivot (and scales pivots to $1$), reaching **reduced row echelon form** where the general or unique solution is read directly.

---

## 3. Worked Textbook Examples (Section 1.2)

### Example 1.2.1 — Gaussian Elimination (Unique Solution)
Solve the system over $\mathbb{R}$
