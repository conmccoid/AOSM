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

    def adaptTransmission(self, tol, maxit):
        # adapt transmission conditions for a specific block

        ui, ut, f = self.formSystem()
        lu = self.factorBlock(self.T0)
        u = lu_solve(lu, f) # initial solution for the block

        # initial difference vectors
        uBlock, uTrace = self.split(u)
        di = uBlock - ui
        dt = uTrace - ut
        a = self.MGS(dt,di)

        # main loop for MGS orthogonalization
        while a > tol and len(self.WTrace) < maxit:
            z = lu_solve(lu, np.concatenate((np.zeros(self.sizeBlock), self.V[-1]))) # solve main block
            d = self.Woodbury(z)
            u += a*d
            di, dt = self.split(d)
            a = a * self.MGS(dt, di) # MGS orthogonalization
            print(f"Process {self.rank}: Iteration {len(self.WTrace)}, norm of difference: {a}", flush=True)

        uBlock, uTrace = self.split(u)
        return uBlock, uTrace, len(self.WTrace), a # return updated solution for the subdomain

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
            # remove v from w
            r = np.dot(self.V[k],dt)*self.S[k]
            dt -= r * self.WTrace[k]
            di -= r * self.WBlock[k]
            v -= r * self.V[k]
            # remove w from v
            r = np.dot(self.WTrace[k],v)*self.S[k]
            v -= r * self.V[k]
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