import numpy as np
from scipy.linalg import lu_factor, lu_solve

from scipy.sparse.linalg import spsolve
from scipy import sparse

from mpi4py import MPI
comm = MPI.COMM_WORLD
rank, size = comm.Get_rank(), comm.Get_size()

# Notation:
# -- i: indicates variables associated with main block
# -- t: indicates variables associated with interface

class AOSM:
    def __init__(self, block, trace, topRight, bottomLeft, rhsBlock, rhsTrace, comm):
        self.comm = comm
        self.rank = comm.Get_rank()
        self.size = comm.Get_size()
        
        # sizes
        self.sizeTrace = np.shape(trace)[0] # size of trace (might be wrong size)
        self.sizeBlock = np.shape(block)[0] # size of block

        # matrix blocks
        self.block = block # diagonal block for this subdomain
        self.trace = trace # trace block of the matrix
        self.topRight = topRight # top right blocks of the matrix
        self.bottomLeft = bottomLeft # bottom left blocks of the matrix

        # RHS
        self.rhsBlock = rhsBlock # right hand sides for each block
        self.rhsTrace = rhsTrace # right hand side for the trace

        # initializing empty objects
        self.WBlock = []
        self.WTrace = []
        self.V = []
        self.ZBlock = []
        self.ZTrace = []

    def initGuess(self,T0=None,u0=None):
        if T0 is None:
            self.T0 = np.zeros_like(self.trace)
        else:
            self.T0 = T0

        if u0 is None:
            self.u0 = np.random.rand(self.sizeBlock+self.sizeTrace)
        else:
            self.u0 = u0

    def formT(self):
        T = self.T0.copy()
        for i in range(len(self.WTrace)):
            T -= np.outer(self.V[i], self.WTrace[i])
        return T
    # this should eventually be replaced with the Schur shuffle or similar

    def factorBlock(self, T):
        matrix = np.block([[self.block, self.topRight],[self.bottomLeft, self.trace + T]])
        return lu_factor(matrix)

    def split(self, u):
        uBlock = u[:self.sizeBlock]
        uTrace = u[self.sizeBlock:]
        return uBlock, uTrace

    def MGS(self, dt, di):
        # Modified Gram-Schmidt orthogonalization (one step)
        v = -self.bottomLeft @ di + self.T0 @ dt
        for k in range(len(self.WTrace)):
            r = np.dot(self.WTrace[k], dt)
            dt -= r * self.WTrace[k]
            di -= r * self.WBlock[k]
            v -= r * self.V[k]
        a = np.linalg.norm(dt)
        dt /= a
        di /= a
        v /= a
        self.WTrace.append(dt)
        self.WBlock.append(di)
        self.V.append(v)
        return a

    def Woodbury(self,z):
        # Woodbury matrix identity
        self.ZBlock.append(z[:self.sizeBlock])
        self.ZTrace.append(z[self.sizeBlock:])
        k = len(self.WTrace)

        Zt = np.column_stack(self.ZTrace)
        Z = np.vstack((np.column_stack(self.ZBlock), Zt))
        d = Z @ np.linalg.solve(np.eye(k) - np.column_stack(self.WTrace).T @ Zt, np.eye(k)[:,-1])
        return d