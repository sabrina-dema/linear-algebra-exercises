# 01. Linear Systems: Preliminaries & Basic Definitions

Structured study notes, definitions, and worked verification examples covering **Section 1.1 (Preliminaries and Definitions)** from *Linear Algebra* (*Data Science & Computational Engineering*).

---

## 1. General Form of a System of Linear Equations
A **system of $m$ linear equations in $n$ unknowns** ($x_1, x_2, \dots, x_n$) with coefficients from a field $F$ (typically $\mathbb{R}$) has the general form:

$$\begin{cases}
a_{11}x_1 + a_{12}x_2 + \cdots + a_{1n}x_n = b_1 \\\\
a_{21}x_1 + a_{22}x_2 + \cdots + a_{2n}x_n = b_2 \\\\
\quad \vdots \\\\
a_{m1}x_1 + a_{m2}x_2 + \cdots + a_{mn}x_n = b_m
\end{cases}$$

* **Unknowns ($x_j$):** The variables to be determined, for $j = 1, 2, \dots, n$.
* **Coefficients ($a_{ij}$):** Elements of the field $F$, where the first index $i$ denotes the **equation (row)** and the second index $j$ denotes the **unknown (column)**.
* **Constant Terms ($b_i$):** The right-hand side elements of each equation, for $i = 1, 2, \dots, m$.

---

## 2. Coefficient Matrix
Arranging the coefficients $a_{ij}$ in a rectangular array with $m$ rows and $n$ columns forms the **coefficient matrix** of the system:

$$A = \begin{pmatrix}
a_{11} & a_{12} & \cdots & a_{1n} \\\\
a_{21} & a_{22} & \cdots & a_{2n} \\\\
\vdots & \vdots & \ddots & \vdots \\\\
a_{m1} & a_{m2} & \cdots & a_{mn}
\end{pmatrix}$$

* **Matrix Entries ($a_{ij}$):** Located at the intersection of row $i$ and column $j$ (for example, $a_{23}$ is in the 2nd row and 3rd column).
* **Square Matrix of Order $n$:** A matrix where the number of rows equals the number of columns ($m = n$).

---

## 3. Solutions & Classification of Linear Systems
A **solution** of the linear system is an ordered $n$-tuple $(k_1, k_2, \dots, k_n) \in F^n$ such that substituting $x_1 = k_1, x_2 = k_2, \dots, x_n = k_n$ satisfies all $m$ equations simultaneously.

Based on the number of solutions over $\mathbb{R}$, every linear system falls into one of three categories:

| Classification | Condition on Solutions | Example System |
| :--- | :--- | :--- |
| **Inconsistent** | Has **no solutions** | $x_1 + 2x_2 = 3$ and $x_1 + 2x_2 = 4$ |
| **Consistent & Determined** | Has **exactly one unique solution** | $x_1 + 3x_2 = 7$ and $x_1 - x_2 = -1$ |
| **Consistent & Undetermined** | Has **infinitely many solutions** (over $\mathbb{R}$) | $2x_1 - x_2 = 1$ and $4x_1 - 2x_2 = 2$ |

---

## 4. Consequence and Equivalence of Linear Systems
* **Consequence of a System:** System $(S_2)$ is a **consequence** of system $(S_1)$ if every solution of $(S_1)$ is also a solution of $(S_2)$. *(Note: Any system with $n$ unknowns is trivially a consequence of an inconsistent system with $n$ unknowns, since the inconsistent system has an empty solution set).*
* **Equivalent Systems:** Two linear systems $(S_1)$ and $(S_2)$ are **equivalent** if each is a consequence of the other—that is, they have the **exact same solution set**. Any two inconsistent systems with the same number of unknowns are equivalent.
* **Solving a Linear System:** Means determining whether the system is consistent or inconsistent, and if consistent, finding **all** of its solutions.

---

## 5. Worked Verification Examples (From Section 1.1)

### Example 1: Verifying an Inconsistent System
Show that the following system over $\mathbb{R}$ is inconsistent:

$$\begin{cases}
x_1 + 2x_2 = 3 \\\\
x_1 + 2x_2 = 4
\end{cases}$$

**Verification:**
Suppose an ordered pair $(k_1, k_2) \in \mathbb{R}^2$ were a solution. Then $k_1 + 2k_2 = 3$ and $k_1 + 2k_2 = 4$ simultaneously, which implies $3 = 4$, a contradiction. Hence, no solution exists and the system is **inconsistent**.

---

### Example 2: Verifying a Consistent & Determined System
Verify that $(1, 2)$ is a solution of the system:

$$\begin{cases}
x_1 + 3x_2 = 7 \\\\
x_1 - x_2 = -1
\end{cases}$$

**Verification:**
Substituting $x_1 = 1$ and $x_2 = 2$ into both equations:

1. First equation: $1 + 3(2) = 1 + 6 = 7$ (holds).
2. Second equation: $1 - 2 = -1$ (holds).

Thus, $(1, 2)$ is a valid solution (and is unique, so the system is **consistent and determined**).

---

### Example 3: Verifying a Consistent & Undetermined System
Show that every ordered pair of the form $(k, 2k - 1)$ with $k \in \mathbb{R}$ is a solution of:

$$\begin{cases}
2x_1 - x_2 = 1 \\\\
4x_1 - 2x_2 = 2
\end{cases}$$

**Verification:**
Substituting $x_1 = k$ and $x_2 = 2k - 1$ for any $k \in \mathbb{R}$:

1. First equation: $2k - (2k - 1) = 2k - 2k + 1 = 1$ (holds for all $k \in \mathbb{R}$).
2. Second equation: $4k - 2(2k - 1) = 4k - 4k + 2 = 2$ (holds for all $k \in \mathbb{R}$).

Because $k$ can take infinitely many real values, the system has infinitely many solutions and is **consistent and undetermined**.
