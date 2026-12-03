import numpy as np
from AOSM import AOSM

class symAOSM(AOSM):
    # symmetric version of AOSM class
    # nb: this should apparently be a Mixin so it's easier to modify trAOSM and retrAOSM
    def __init__(self, block, trace, topRight, bottomLeft, rhsBlock, rhsTrace, comm):
        super().__init__(block, trace, topRight, bottomLeft, rhsBlock, rhsTrace, comm)
        self.S = []
        # should also include a check for symmetry

    def MGS(self, dt, di):
        # Modified Gram-Schmidt ortho. for symmetric matrices
        v = -self.bottomLeft @ di + self.T0 @ dt
        for k in range(len(self.WTrace)):
            # remove w from v
            r = np.dot(self.WTrace[k],v)*self.S[k]
            dt -= r * self.WTrace[k]
            di -= r * self.WBlock[k]
            v -= r * self.V[k]
            # NOTE: r should also be calculated by np.dot(self.V[k],dt)*self.S[k], but that version is unstable
            # actually, this too is unstable: too many iterations and the global reconstruction falls apart
        a = np.dot(v,dt)
        self.S.append(np.sign(a))
        a = np.sqrt(self.S[-1]*a)
        dt /= a
        di /= a
        v /= a
        self.WTrace.append(dt)
        self.WBlock.append(di)
        self.V.append(v)
        return a

    def formT(self): # nb: this won't work for the time being
        T = self.T0.copy()
        for i in range(len(self.WTrace)):
            T -= np.outer(self.V[i], self.S[i]*self.V[i])
        return T

    # symmetric factorBlock?
    
    def Woodbury(self,z):
        # Woodbury matrix identity
        self.ZBlock.append(z[:self.sizeBlock])
        self.ZTrace.append(z[self.sizeBlock:])
        I = np.eye(len(self.V))

        Zt = np.column_stack(self.ZTrace)
        Z = np.vstack((np.column_stack(self.ZBlock), Zt))
        d = Z @ np.linalg.solve(I - np.diag(self.S) @ np.column_stack(self.V).T @ Zt, I[:,-1])
        return d