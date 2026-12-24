"""Small 2D frame solver: statics, linear buckling and natural frequencies.

Euler-Bernoulli members, no shear deformation. Units are up to the user, but
must be consistent (this project uses kN, m, t and s). Each node has three
degrees of freedom: x, y and rotation (counter-clockwise positive).
"""
import numpy as np


class Frame:
    def __init__(self):
        self.nodes = []
        self.members = []
        self.supports = {}  # dof -> prescribed displacement
        self.loads = {}  # dof -> force or moment

    def node(self, x, y, fix="", **settle):
        """Add a node. fix is any of 'x', 'y', 'r'; settle gives dx, dy or dr."""
        i = len(self.nodes)
        self.nodes.append((x, y))
        for k, name in enumerate("xyr"):
            if name in fix:
                self.supports[3 * i + k] = settle.get("d" + name, 0.0)
        return i

    def member(self, i, j, E, A, I, m=0.0, w=0.0, strain=0.0):
        """Add a member with mass per length m, load w along its local y axis,
        and a free (thermal) axial strain."""
        self.members.append((i, j, E, A, I, m, w, strain))

    def line(self, start, end, n, fix_start="", fix_end="", **props):
        """Straight chain of n members. Returns the node numbers."""
        points = np.linspace(start, end, n + 1)
        ids = [
            self.node(*p, fix=fix_start if k == 0 else fix_end if k == n else "")
            for k, p in enumerate(points)
        ]
        for i, j in zip(ids, ids[1:]):
            self.member(i, j, **props)
        return ids

    def load(self, i, fx=0.0, fy=0.0, mz=0.0):
        for k, f in enumerate((fx, fy, mz)):
            self.loads[3 * i + k] = self.loads.get(3 * i + k, 0.0) + f

    def _geometry(self, member):
        i, j = member[:2]
        dx, dy = np.subtract(self.nodes[j], self.nodes[i])
        L = np.hypot(dx, dy)
        c, s = dx / L, dy / L
        R = np.array([[c, s, 0], [-s, c, 0], [0, 0, 1]])
        T = np.kron(np.eye(2), R)
        dofs = [3 * i, 3 * i + 1, 3 * i + 2, 3 * j, 3 * j + 1, 3 * j + 2]
        return L, T, dofs

    @staticmethod
    def _stiffness(E, A, I, L):
        a, b = E * A / L, E * I / L**3
        k = np.zeros((6, 6))
        k[np.ix_([0, 3], [0, 3])] = a * np.array([[1, -1], [-1, 1]])
        k[np.ix_([1, 2, 4, 5], [1, 2, 4, 5])] = b * np.array(
            [
                [12, 6 * L, -12, 6 * L],
                [6 * L, 4 * L**2, -6 * L, 2 * L**2],
                [-12, -6 * L, 12, -6 * L],
                [6 * L, 2 * L**2, -6 * L, 4 * L**2],
            ]
        )
        return k

    @staticmethod
    def _fixed_end(E, A, w, strain, L):
        """Nodal forces equivalent to the member load and the free strain."""
        n = E * A * strain
        return np.array([-n, w * L / 2, w * L**2 / 12, n, w * L / 2, -w * L**2 / 12])

    def _assemble(self, local):
        K = np.zeros((3 * len(self.nodes),) * 2)
        for member in self.members:
            L, T, dofs = self._geometry(member)
            K[np.ix_(dofs, dofs)] += T.T @ local(member, L) @ T
        return K

    def _free(self):
        return [d for d in range(3 * len(self.nodes)) if d not in self.supports]

    def solve(self):
        """Return displacements, support reactions and member end forces."""
        K = self._assemble(lambda e, L: self._stiffness(*e[2:5], L))
        F = np.zeros(len(K))
        for d, f in self.loads.items():
            F[d] += f
        for e in self.members:
            L, T, dofs = self._geometry(e)
            F[dofs] += T.T @ self._fixed_end(e[2], e[3], e[6], e[7], L)
        u = np.zeros(len(K))
        for d, value in self.supports.items():
            u[d] = value
        free = self._free()
        u[free] = np.linalg.solve(K[np.ix_(free, free)], (F - K @ u)[free])
        ends = []
        for e in self.members:
            L, T, dofs = self._geometry(e)
            k = self._stiffness(*e[2:5], L)
            ends.append(k @ T @ u[dofs] - self._fixed_end(e[2], e[3], e[6], e[7], L))
        return u.reshape(-1, 3), (K @ u - F).reshape(-1, 3), np.array(ends)

    def buckling(self, modes=1):
        """Load factors at which the applied loads cause linear buckling."""
        _, _, ends = self.solve()
        axial = iter(ends[:, 3])  # tension positive

        def geometric(e, L):
            g = np.zeros((6, 6))
            g[np.ix_([1, 2, 4, 5], [1, 2, 4, 5])] = (next(axial) / (30 * L)) * np.array(
                [
                    [36, 3 * L, -36, 3 * L],
                    [3 * L, 4 * L**2, -3 * L, -(L**2)],
                    [-36, -3 * L, 36, -3 * L],
                    [3 * L, -(L**2), -3 * L, 4 * L**2],
                ]
            )
            return g

        K = self._assemble(lambda e, L: self._stiffness(*e[2:5], L))
        G = self._assemble(geometric)
        # K v = factor * (-G) v, solved as an eigenproblem for 1 / factor
        values = self._eigen(K, -G)
        return 1 / values[values > 1e-12 * values.max()][:modes]

    def frequencies(self, modes=1):
        """Natural frequencies in Hz."""

        def mass(e, L):
            a = np.zeros((6, 6))
            a[np.ix_([0, 3], [0, 3])] = np.array([[140, 70], [70, 140]])
            a[np.ix_([1, 2, 4, 5], [1, 2, 4, 5])] = np.array(
                [
                    [156, 22 * L, 54, -13 * L],
                    [22 * L, 4 * L**2, 13 * L, -3 * L**2],
                    [54, 13 * L, 156, -22 * L],
                    [-13 * L, -3 * L**2, -22 * L, 4 * L**2],
                ]
            )
            return e[5] * L / 420 * a

        K = self._assemble(lambda e, L: self._stiffness(*e[2:5], L))
        values = self._eigen(K, self._assemble(mass))
        return 1 / (2 * np.pi * np.sqrt(values[:modes]))

    def _eigen(self, K, B):
        """Eigenvalues mu of B v = mu K v, largest first."""
        free = self._free()
        inverse = np.linalg.inv(np.linalg.cholesky(K[np.ix_(free, free)]))
        return np.linalg.eigvalsh(inverse @ B[np.ix_(free, free)] @ inverse.T)[::-1]
