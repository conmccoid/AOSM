# global-AOSM -- "global" version of multi-subdomain AOSM
# We assume that input is the blocks of the larger matrix, with the trace already identified.

import numpy as np

from mpi4py import MPI
from trAOSM import trAOSM

class globalAOSM(trAOSM):
    def WoodburyGlobal(self,sys,uTrace,uOld): # nb: SINGULAR
        # new Woodbury version for global adaptation
        # 1. pass V and WTrace to other subdomains
        send = [None]*self.size
        for j in range(self.size):
            if j == self.rank: continue
            send[j] = [self.V[-1],self.WTrace[-1],uOld]
        recv = self.comm.alltoall(send)
        V=[]
        x=[]
        for j in range(self.size):
            if j == self.rank: continue
            V.append(recv[j][0])
            self.WGlobal.append(recv[j][1])
            x.append(np.dot(self.WGlobal[-1],uTrace - recv[j][2]))
        # 2. solve Z = A \ V
        Z = sys.solve(np.vstack((np.zeros((self.sizeBlock,self.size-1)), np.column_stack(V))))
        self.ZBlock.append(Z[:self.sizeBlock][:]) # first several rows (?)
        self.ZTrace.append(Z[self.sizeBlock:][:]) # last several rows (?)
        k = len(self.WGlobal)
        # 3. solve Woodbury system
        Zt = np.column_stack(self.ZTrace)
        Z = np.vstack((np.column_stack(self.ZBlock),Zt))
        x = np.concatenate((np.zeros(k - len(x)),x))
        s = Z @ np.linalg.solve(np.eye(k) - np.column_stack(self.WGlobal).T @ Zt, x)
        return s

    def main(self, tol, maxit, sym=False): # overwrite of base class method
        # as part of base main, include continued adaptation to TCs

        self.setup() # setup matrices and vectors
        uBlock, uTrace, N_it, _ = self.adaptTransmission(tol, maxit) # find adapted transmission conditions
        self.T = self.formT(sym) # update T matrix for this block
        N_total = self.comm.allreduce(N_it, op=MPI.SUM) # sum number of iterations
        if self.rank==0:
            print(f"Total number of iterations to adapt TCs: {N_total}", flush=True)
        self.comm.Barrier() # synchronize processes

        sys = self.formSys(self.formS())

        # resets
        self.T0 = self.T.copy()
        self.WTrace=[]
        self.WBlock=[]
        self.V=[]
        self.ZBlock=[]
        self.ZTrace=[]
        # new objects for global Woodbury
        self.WGlobal=[]

        # initial difference vectors
        rhsTrace = self.formRHS(uBlock, uTrace)
        uOld = uTrace.copy()
        u = sys.solve(np.concatenate((self.rhsBlock, rhsTrace)))
        s = u - np.concatenate((uBlock, uTrace))
        si, st = self.split(s)
        _ = self.MGS(st, si) # stores new v and w vectors for this block
        uBlock, uTrace = self.split(u)
        res = self.formResidual(uBlock, uTrace)

        # main loop
        counter=0
        while res > 1e-8: # while residual is large
            # Woodbury solve
            s = self.WoodburyGlobal(sys,uTrace,uOld)
            uOld = uTrace.copy()
            u += s # s must be added to u before it is modified by MGS
            uBlock, uTrace = self.split(u) # store new solutions
            si, st = self.split(s)
            _ = self.MGS(st, si) # MGS orthogonalization

            res = self.formResidual(uBlock, uTrace) # update residual
            counter+=1 # increment counter
            if self.rank==0:
                print(f"Iteration: {counter}, Residual: {res}", flush=True)

        uTraceGlobal = self.globalizeUTrace(uTrace)
        return uBlock, uTraceGlobal