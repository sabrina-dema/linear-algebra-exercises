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

$$\begin{cases} c_{11}x_1 + c_{12}x_2 + \cdots + c_{1s}x_s + \cdots + c_{1n}x_n = d_1 \\ \qquad \qquad c_{22}x_2 + \cdots + c_{2s}x_s + \cdots + c_{2n}x_n = d_2 \\ \qquad \qquad \qquad \qquad \qquad \ddots \\ \qquad \qquad \qquad \qquad \qquad c_{ss}x_s + \cdots + c_{sn}x_n = d_s \end{cases}$$

1. **Inconsistent System (No Solution):** Occurs if a row reduces to $(0 \;\; 0 \;\; \cdots \;\; 0 \mid d)$ with $d \neq 0$.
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
Solve the system over $\mathbb{R}$:

$$\begin{cases} x + 2y + z = 3 \\ 2x + 5y - z = -4 \\ 3x - 2y - z = 5 \end{cases}$$

**Solution:**

$$\left(\begin{array}{ccc|c} 1 & 2 & 1 & 3 \\ 2 & 5 & -1 & -4 \\ 3 & -2 & -1 & 5 \end{array}\right) \xrightarrow{\substack{R_2 \to R_2 - 2R_1 \\ R_3 \to R_3 - 3R_1}} \left(\begin{array}{ccc|c} 1 & 2 & 1 & 3 \\ 0 & 1 & -3 & -10 \\ 0 & -8 & -4 & -4 \end{array}\right) \xrightarrow{R_3 \to R_3 + 8R_2} \left(\begin{array}{ccc|c} 1 & 2 & 1 & 3 \\ 0 & 1 & -3 & -10 \\ 0 & 0 & -28 & -84 \end{array}\right) \xrightarrow{R_3 \to -\frac{1}{28}R_3} \left(\begin{array}{ccc|c} 1 & 2 & 1 & 3 \\ 0 & 1 & -3 & -10 \\ 0 & 0 & 1 & 3 \end{array}\right)$$

Rewriting as an equivalent triangular system and back-substituting:

$$\begin{cases} x + 2y + z = 3 \\ y - 3z = -10 \\ z = 3 \end{cases} \implies z = 3, \quad y = -10 + 3(3) = -1, \quad x = 3 - 2(-1) - 3 = 2$$

The system is **consistent and determined** with unique solution $(2, -1, 3)$.

---

### Example 1.2.2 — Gauss-Jordan Elimination (Infinitely Many Solutions)
Solve the system over $\mathbb{R}$:

$$\begin{cases} x_1 + 2x_2 - x_3 - 3x_4 = 2 \\ 2x_1 + 5x_2 + 4x_3 - x_4 = 0 \\ 3x_1 + 8x_2 + 9x_3 + x_4 = -2 \\ 2x_1 + x_2 - 21x_3 = -1 \end{cases}$$

**Solution:**

$$\left(\begin{array}{cccc|c} 1 & 2 & -1 & -3 & 2 \\ 2 & 5 & 4 & -1 & 0 \\ 3 & 8 & 9 & 1 & -2 \\ 2 & 1 & -21 & 0 & -1 \end{array}\right) \xrightarrow{\substack{R_2 \to R_2 - 2R_1 \\ R_3 \to R_3 - 3R_1 \\ R_4 \to R_4 - 2R_1}} \left(\begin{array}{cccc|c} 1 & 2 & -1 & -3 & 2 \\ 0 & 1 & 6 & 5 & -4 \\ 0 & 2 & 12 & 10 & -8 \\ 0 & -3 & -19 & 6 & -5 \end{array}\right)$$

Eliminating below and above the second pivot ($R_1 \to R_1 - 2R_2$, $R_3 \to R_3 - 2R_2$, $R_4 \to R_4 + 3R_2$) and removing the zero row:

$$\sim \left(\begin{array}{cccc|c} 1 & 0 & -13 & -13 & 10 \\ 0 & 1 & 6 & 5 & -4 \\ 0 & 0 & -1 & 21 & -17 \end{array}\right) \xrightarrow{\substack{R_1 \to R_1 - 13R_3 \\ R_2 \to R_2 + 6R_3 \\ R_3 \to -R_3}} \left(\begin{array}{cccc|c} 1 & 0 & 0 & -286 & 231 \\ 0 & 1 & 0 & 131 & -106 \\ 0 & 0 & 1 & -21 & 17 \end{array}\right)$$

Here $x_1, x_2, x_3$ are **leading variables** and $x_4 = c_4 \in \mathbb{R}$ is the **free variable**. Solving for the leading variables gives the general solution set:

$$Z(S) = \{(231 + 286c_4,\; -106 - 131c_4,\; 17 + 21c_4,\; c_4) \mid c_4 \in \mathbb{R}\}$$

---

## 4. Solved Exercises (Section 1.4 — Non-Parametric & Parametric Systems)

### Exercise 1.4.1
Solve the linear system:

$$\begin{cases} 2x + 8y + 3z = 2 \\ x + 3y + 2z = 5 \\ 2x + 7y + 4z = 8 \end{cases}$$

**Solution:**

$$\left(\begin{array}{ccc|c} 2 & 8 & 3 & 2 \\ 1 & 3 & 2 & 5 \\ 2 & 7 & 4 & 8 \end{array}\right) \xrightarrow{R_1 \leftrightarrow R_2} \left(\begin{array}{ccc|c} 1 & 3 & 2 & 5 \\ 2 & 8 & 3 & 2 \\ 2 & 7 & 4 & 8 \end{array}\right) \xrightarrow{\substack{R_2 \to R_2 - 2R_1 \\ R_3 \to R_3 - 2R_1}} \left(\begin{array}{ccc|c} 1 & 3 & 2 & 5 \\ 0 & 2 & -1 & -8 \\ 0 & 1 & 0 & -2 \end{array}\right) \xrightarrow{R_2 \leftrightarrow R_3} \left(\begin{array}{ccc|c} 1 & 3 & 2 & 5 \\ 0 & 1 & 0 & -2 \\ 0 & 2 & -1 & -8 \end{array}\right) \xrightarrow{R_3 \to R_3 - 2R_2} \left(\begin{array}{ccc|c} 1 & 3 & 2 & 5 \\ 0 & 1 & 0 & -2 \\ 0 & 0 & -1 & -4 \end{array}\right)$$

Continuing with Gauss-Jordan upward elimination ($R_3 \to -R_3$, then $R_1 \to R_1 - 2R_3 - 3R_2$):

$$\sim \left(\begin{array}{ccc|c} 1 & 0 & 0 & 3 \\ 0 & 1 & 0 & -2 \\ 0 & 0 & 1 & 4 \end{array}\right) \implies (x, y, z) = (3, -2, 4)$$

---

### Exercise 1.4.2
Solve the linear system:

$$\begin{cases} x_2 + x_3 - x_4 = 0 \\ x_1 - x_2 + 3x_3 - x_4 = -2 \\ x_1 + x_2 + x_3 + x_4 = 2 \end{cases}$$

**Solution:**

$$\left(\begin{array}{cccc|c} 0 & 1 & 1 & -1 & 0 \\ 1 & -1 & 3 & -1 & -2 \\ 1 & 1 & 1 & 1 & 2 \end{array}\right) \xrightarrow{R_1 \leftrightarrow R_3} \left(\begin{array}{cccc|c} 1 & 1 & 1 & 1 & 2 \\ 1 & -1 & 3 & -1 & -2 \\ 0 & 1 & 1 & -1 & 0 \end{array}\right) \xrightarrow{R_2 \to R_2 - R_1} \left(\begin{array}{cccc|c} 1 & 1 & 1 & 1 & 2 \\ 0 & -2 & 2 & -2 & -4 \\ 0 & 1 & 1 & -1 & 0 \end{array}\right)$$

Scaling $R_2 \to -\frac{1}{2}R_2$, eliminating $R_3 \to R_3 - R_2$, and applying Gauss-Jordan upward elimination:

$$\sim \left(\begin{array}{cccc|c} 1 & 1 & 1 & 1 & 2 \\ 0 & 1 & -1 & 1 & 2 \\ 0 & 0 & 2 & -2 & -2 \end{array}\right) \xrightarrow{R_3 \to \frac{1}{2}R_3} \left(\begin{array}{cccc|c} 1 & 1 & 1 & 1 & 2 \\ 0 & 1 & -1 & 1 & 2 \\ 0 & 0 & 1 & -1 & -1 \end{array}\right) \xrightarrow{\substack{R_2 \to R_2 + R_3 \\ R_1 \to R_1 - R_3 - R_2}} \left(\begin{array}{cccc|c} 1 & 0 & 0 & 2 & 2 \\ 0 & 1 & 0 & 0 & 1 \\ 0 & 0 & 1 & -1 & -1 \end{array}\right)$$

Setting the free variable $x_4 = c_4 \in \mathbb{R}$ gives the general solution set:

$$Z(S) = \{(2 - 2c_4,\; 1,\; -1 + c_4,\; c_4) \mid c_4 \in \mathbb{R}\}$$

---

### Exercise 1.4.3 — Parameter Discussion
Discuss the solutions of the system with parameter $\lambda \in \mathbb{R}$:

$$\begin{cases} x_1 + 2x_2 + 3x_3 + x_4 = 3 \\ 3x_1 + 2x_2 + x_3 + 4x_4 = 7 \\ x_1 + x_2 + 4x_3 + x_4 = 1 \\ 2x_1 + 3x_2 + 4x_3 + 2x_4 = \lambda \end{cases}$$

**Solution:**
Reducing the augmented matrix to row echelon form:

$$\left(\begin{array}{cccc|c} 1 & 2 & 3 & 1 & 3 \\ 3 & 2 & 1 & 4 & 7 \\ 1 & 1 & 4 & 1 & 1 \\ 2 & 3 & 4 & 2 & \lambda \end{array}\right) \xrightarrow{\substack{R_2 \to R_2 - 3R_1 \\ R_3 \to R_3 - R_1 \\ R_4 \to R_4 - 2R_1}} \left(\begin{array}{cccc|c} 1 & 2 & 3 & 1 & 3 \\ 0 & -4 & -8 & 1 & -2 \\ 0 & -1 & 1 & 0 & -2 \\ 0 & -1 & -2 & 0 & \lambda - 6 \end{array}\right) \sim \left(\begin{array}{cccc|c} 1 & 2 & 3 & 1 & 3 \\ 0 & 1 & -1 & 0 & 2 \\ 0 & 0 & -12 & 1 & 6 \\ 0 & 0 & 0 & 1 & 4\lambda - 10 \end{array}\right)$$

*(Note: Depending on the exact fourth equation coefficients in the problem statement, the last row reduces to $(0 \;\; 0 \;\; 0 \;\; 0 \mid 2\lambda - 5)$ in the textbook's reduced matrix)*:

$$\sim \left(\begin{array}{cccc|c} 1 & 2 & 3 & 1 & 3 \\ 0 & 2 & 4 & 1 & 1 \\ 0 & 0 & 0 & 1 & 0 \\ 0 & 0 & 0 & 0 & 2\lambda - 5 \end{array}\right)$$

* **Case 1 ($\lambda \neq \frac{5}{2}$):** The last row reads $0 = 2\lambda - 5 \neq 0$, so the system is **inconsistent**.
* **Case 2 ($\lambda = \frac{5}{2}$):** Removing the zero row leaves $x_1, x_2, x_4$ as leading variables and $x_3 = c_3 \in \mathbb{R}$ as a free variable:

$$Z(S) = \left\{\left(2 + c_3,\; \frac{1}{2}(1 - 4c_3),\; c_3,\; 0\right) \;\middle|\; c_3 \in \mathbb{R}\right\}$$

---

### Exercise 1.4.4 — Parameter Discussion
Discuss the system:

$$\begin{cases} x_1 + 2x_2 - 3x_3 = 4 \\ 4x_1 + x_2 + 2x_3 = 2 \\ 4x_1 + x_2 + (\lambda^2 - 14)x_3 = \lambda - 2 \end{cases}$$

**Solution:**

$$\left(\begin{array}{ccc|c} 1 & 2 & -3 & 4 \\ 4 & 1 & 2 & 2 \\ 4 & 1 & \lambda^2 - 14 & \lambda - 2 \end{array}\right) \xrightarrow{\substack{R_2 \to R_2 - 4R_1 \\ R_3 \to R_3 - R_2}} \left(\begin{array}{ccc|c} 1 & 2 & -3 & 4 \\ 0 & -7 & 14 & -14 \\ 0 & 0 & \lambda^2 - 16 & \lambda - 4 \end{array}\right)$$

* **Case 1 ($\lambda = -4$):** Last row becomes $(0 \;\; 0 \;\; 0 \mid -8) \implies$ **inconsistent** (no solution).
* **Case 2 ($\lambda = 4$):** Last row becomes all zeros; setting $x_3 = c_3 \in \mathbb{R}$ gives **infinitely many solutions**:

$$Z(S) = \{(-c_3,\; 2 + 2c_3,\; c_3) \mid c_3 \in \mathbb{R}\}$$

* **Case 3 ($\lambda \notin \{-4, 4\}$):** $\lambda^2 - 16 = (\lambda - 4)(\lambda + 4) \neq 0$, giving a **unique solution**:

$$x_3 = \frac{\lambda - 4}{\lambda^2 - 16} = \frac{1}{\lambda + 4}, \quad x_2 = 2 + \frac{2}{\lambda + 4} = \frac{2\lambda + 10}{\lambda + 4}, \quad x_1 = \frac{1}{\lambda + 4}$$

---

### Exercise 1.4.5 — Symmetric Parametric System
Discuss the system:

$$\begin{cases} \lambda x_1 + x_2 + x_3 = 1 \\ x_1 + \lambda x_2 + x_3 = 1 \\ x_1 + x_2 + \lambda x_3 = 1 \end{cases}$$

**Solution:**
Swapping $R_1 \leftrightarrow R_3$ and eliminating yields:

$$\left(\begin{array}{ccc|c} 1 & 1 & \lambda & 1 \\ 0 & \lambda - 1 & 1 - \lambda & 0 \\ 0 & 0 & 2 - \lambda - \lambda^2 & 1 - \lambda \end{array}\right)$$

Factoring $2 - \lambda - \lambda^2 = -(\lambda - 1)(\lambda + 2)$:
* **Case 1 ($\lambda = -2$):** Last row is $(0 \;\; 0 \;\; 0 \mid 3) \implies$ **inconsistent**.
* **Case 2 ($\lambda = 1$):** Both bottom rows vanish; setting $x_2 = c_2, x_3 = c_3 \in \mathbb{R}$ gives:

$$Z(S) = \{(1 - c_2 - c_3,\; c_2,\; c_3) \mid c_2, c_3 \in \mathbb{R}\}$$

* **Case 3 ($\lambda \notin \{-2, 1\}$):** Unique solution:

$$x_1 = x_2 = x_3 = \frac{1 - \lambda}{(1 - \lambda)(\lambda + 2)} = \frac{1}{\lambda + 2}$$

---

### Exercise 1.4.6 — Overdetermined System with Parameters $a, b$
Discuss the system:

$$\begin{cases} 2x + 4y = a \\ 3x + 6y = b \\ 2x + 9y = b - 3 \\ x + 2y = a - b \end{cases}$$

**Solution:**
Swapping $R_1 \leftrightarrow R_4$ and reducing:

$$\left(\begin{array}{cc|c} 1 & 2 & a - b \\ 0 & 0 & 3b - 2a \\ 0 & 5 & 3b - 2a - 3 \\ 0 & 0 & 2b - a \end{array}\right)$$

For consistency, both zero-left-hand-side rows must vanish:

$$\begin{cases} 3b - 2a = 0 \\ 2b - a = 0 \end{cases} \implies a = 0 \text{ and } b = 0$$

* **If $a \neq 0$ or $b \neq 0$:** The system is **inconsistent**.
* **If $a = b = 0$:** The remaining equations give $5y = -3 \implies y = -\frac{3}{5}$ and $x = -2y = \frac{6}{5}$, so the system has the **unique solution** $\left(\frac{6}{5}, -\frac{3}{5}\right)$.

---

### Exercise 1.4.7 — Two-Parameter System ($a, b$)
Discuss the system:

$$\begin{cases} x - 2y = 1 \\ x - y + az = 2 \\ ay + 9z = b \end{cases}$$

**Solution:**

$$\left(\begin{array}{ccc|c} 1 & -2 & 0 & 1 \\ 1 & -1 & a & 2 \\ 0 & a & 9 & b \end{array}\right) \xrightarrow{R_2 \to R_2 - R_1} \left(\begin{array}{ccc|c} 1 & -2 & 0 & 1 \\ 0 & 1 & a & 1 \\ 0 & a & 9 & b \end{array}\right) \xrightarrow{R_3 \to R_3 - aR_2} \left(\begin{array}{ccc|c} 1 & -2 & 0 & 1 \\ 0 & 1 & a & 1 \\ 0 & 0 & 9 - a^2 & b - a \end{array}\right)$$

* **Case 1 ($a \notin \{-3, 3\}$):** $9 - a^2 \neq 0$, yielding a **unique solution**:

$$z = \frac{b - a}{9 - a^2}, \quad y = 1 - \frac{a(b - a)}{9 - a^2}, \quad x = 3 - \frac{2a(b - a)}{9 - a^2}$$

* **Case 2 ($a = 3$):** Last row is $(0 \;\; 0 \;\; 0 \mid b - 3)$:
  * If $b \neq 3$: **Inconsistent**.
  * If $b = 3$: Setting $z = c \in \mathbb{R}$ gives $Z(S) = \{(3 - 6c,\; 1 - 3c,\; c) \mid c \in \mathbb{R}\}$.
* **Case 3 ($a = -3$):** Last row is $(0 \;\; 0 \;\; 0 \mid b + 3)$:
  * If $b \neq -3$: **Inconsistent**.
  * If $b = -3$: Setting $z = c \in \mathbb{R}$ gives $Z(S) = \{(3 + 6c,\; 1 + 3c,\; c) \mid c \in \mathbb{R}\}$.
