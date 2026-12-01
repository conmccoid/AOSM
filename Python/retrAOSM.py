# trace-AOSM -- basic version of multi-subdomain AOSM
# We assume that input is the blocks of the larger matrix, with the trace already identified.

import numpy as np
from scipy.linalg import lu_factor, lu_solve

# for an eventual sparse version
from scipy.sparse.linalg import spsolve
from scipy import sparse

from mpi4py import MPI
from AOSM import AOSM

class retrAOSM(AOSM):
    def restrictTrace(self):
        # row and column indices of the trace block that are non-zero in the bottom left and top right blocks
        self.traceRows = np.flatnonzero(np.any(self.bottomLeft != 0, axis=1))
        self.traceCols = np.flatnonzero(np.any(self.topRight != 0, axis=0))

        self.topRight = self.topRight[:,self.traceCols] # top right blocks of the matrix
        self.bottomLeft = self.bottomLeft[self.traceRows, :] # bottom left blocks of the matrix
        self.traceLocal = self.trace[np.ix_(self.traceRows, self.traceCols)] # restricted trace block of the matrix

        mod = np.linalg.solve(self.block, self.rhsBlock)
        self.rhsMod = np.dot(self.bottomLeft, mod)

        allRows = self.comm.allgather(self.traceRows) # gather row and col indices
        allCols = self.comm.allgather(self.traceCols)
        self.nbr = {} # initialize list of neighbours (?)
        N = np.zeros(self.sizeTrace) # initialize multiplicity vector
        for j in range(self.size):
            if j == self.rank: continue # skip local objects
            # intersect traceRows and allRows[j]
            r, ri, _ = np.intersect1d(self.traceRows, allRows[j], assume_unique=True, return_indices=True)
            c, ci, _ = np.intersect1d(self.traceCols, allCols[j], assume_unique=True, return_indices=True)
            if r.size and c.size:
                self.nbr[j] = (ri, ci) # store global indices that are shared between rank 'rank' and rank 'j'
                N[allRows[j]] += 1 # increment multiplicity for shared rows
        weightsLocal = np.divide(1, N, out=np.zeros_like(N), where=N!=0) # weights for prolongation
        # send weights to neighbours
        send = [None]*self.size
        for j, (ri, ci) in self.nbr.items():
            send[j] = weightsLocal[allRows[j]] # send weights to neighbour j (now size of restricted trace in j)
        recv = self.comm.alltoall(send)
        self.weights = {} # initialize weights for each neighbour
        for j, (ri, ci) in self.nbr.items():
            self.weights[j] = recv[j] # store weights for each neighbour

    def factorBlock(self, T):
        matrix = np.block([[self.block, self.topRight],[self.bottomLeft, self.traceLocal + T]])
        return lu_factor(matrix)

    def adaptTransmission(self, tol, maxit):
        # adapt transmission conditions for a specific block

        # rename variables for brevity
        rhsModLocal = np.zeros(self.sizeTrace)
        rhsModLocal[self.traceRows] = self.rhsMod
        rhsModTotal = np.zeros(self.sizeTrace)
        self.comm.Allreduce(rhsModLocal, rhsModTotal, op=MPI.SUM)
        ftri = (self.rhsTrace - rhsModTotal + 2*rhsModLocal)[self.traceRows] # nb: reconsider this...

        # initial guesses
        self.T0 = np.zeros_like(self.traceLocal)
        ut = np.random.rand(self.traceRows.size)
        # uit = ftri
        ui = -np.linalg.solve(self.block, self.topRight @ ut)
        f = np.concatenate((self.rhsBlock, ftri - self.bottomLeft @ ui + self.T0 @ ut))
        lu = self.factorBlock(self.T0)
        u = lu_solve(lu, f) # initial solution for the block

        # initial difference vectors
        uBlock, uTrace = self.split(u)
        di = uBlock - ui
        dt = uTrace - ut
        a = self.MGS(dt, di)

        # main loop for MGS orthogonalization
        while a > tol and len(self.WTrace) < maxit:
            z = lu_solve(lu, np.concatenate((np.zeros(self.sizeBlock), self.V[-1]))) # solve main block
            d = self.Woodbury(z)
            u += a*d
            di, dt = self.split(d)
            a = a * self.MGS(dt, di)
            print(f"Process {self.rank}: Iteration {len(self.WTrace)}, norm of difference: {a}", flush=True)

        uBlock, uTrace = self.split(u)
        return uBlock, uTrace, len(self.WTrace), a # return updated solution for the subdomain

    def globalizeUTrace(self, uTrace):
        # average uTrace over all neighbouring processes
        # if there is no self.multiplicity, compute self.multiplicity
        if not hasattr(self, 'multiplicity'):
            self.multiplicity = 1 + self.sumNeighbours(np.ones(self.traceCols.size),'col')
        self.comm.Barrier()
        uTraceGlobal = np.zeros(self.sizeTrace)
        uTraceGlobal[self.traceCols] = uTrace / self.multiplicity
        self.comm.Allreduce(MPI.IN_PLACE, uTraceGlobal, op=MPI.SUM)
        return uTraceGlobal

    def formResidual(self, uBlock, uTrace):
        # residual needs to be global so that subprocesses don't stop until everyone is done
        # otherwise, collectives like self.comm.alltoall() will hang
        uTraceGlobal = self.globalizeUTrace(uTrace)
        resTrace = np.zeros_like(uTraceGlobal)
        resTrace[self.traceRows] = self.bottomLeft @ uBlock
        self.comm.Allreduce(MPI.IN_PLACE, resTrace, op=MPI.SUM) # sum all contributions from all processes
        resTrace += self.trace @ uTraceGlobal - self.rhsTrace # compute residual on trace

        resBlock = self.block @ uBlock + self.topRight @ uTraceGlobal[self.traceCols] - self.rhsBlock # compute residual on block
        res = np.linalg.norm(resBlock)**2
        res = self.comm.allreduce(res, op=MPI.SUM)
        res += np.linalg.norm(resTrace)**2
        return np.sqrt(res)

    def sumNeighbours(self, obj, type='row'):
        # sum an object over all neighbouring ranks
        send = [None]*self.size # initialize data to send to other ranks
        for j, (ri, ci) in self.nbr.items(): # for each neighbouring rank
            if type=='mat':
                send[j] = obj[np.ix_(ri,ci)] # send those parts of obj that are shared
            elif type=='row':
                send[j] = obj[ri]
            elif type=='col':
                send[j] = obj[ci]
        recv = self.comm.alltoall(send) # send data to appropriate ranks
        out = np.zeros(obj.shape) # initialize object to output results
        for j, (ri, ci) in self.nbr.items():
            if type=='mat':
                out[np.ix_(ri,ci)] += recv[j] # sum up all values from neighbours
            elif type=='row':
                out[ri] += recv[j]
            elif type=='col':
                out[ci] += recv[j]
        return out

    def main(self,tol,maxit):
        # initial guess
        # problem parameters

        self.restrictTrace() # setup matrices and vectors

        # prepare for global iteration
        uBlock, uTrace, N_it, _ = self.adaptTransmission(tol, maxit) # find adapted transmission conditions
        self.T = self.formT() # update the T matrix for this block
        N_total = self.comm.allreduce(N_it, op=MPI.SUM) # sum number of iterations from all processes
        if self.rank==0:
            print(f"Total number of iterations to adapt TCs: {N_total}", flush=True)
        self.comm.Barrier() # synchronize processes

        # gather all T matrices from all processes
        S = self.sumNeighbours(self.T, 'mat')
        lu = self.factorBlock(S)

        traceCols = self.trace[:,self.traceCols]

        res = self.formResidual(uBlock, uTrace)

        # main loop
        counter=0
        while res > 1e-8: # while residual is large
            # build right hand side
            # off diagonal portions of Att
            send = [None]*self.size
            for j, (ri,ci) in self.nbr.items():
                uTrace_j = uTrace * self.weights[j] # weighted average for prolongation (important when multiplying by Att)
                uTrace_j[ci] = 0 # remove any part associated with i-th trace (I - Ri'Ri)
                send[j] = traceCols @ uTrace_j # multiply all rows of Att by neighbouring uTrace
            recv = self.comm.alltoall(send) # receive neighbouring uTrace contributions
            rhsOffDiagonal = np.zeros(uTrace.shape)
            for j in self.nbr:
                rhsOffDiagonal += recv[j][self.traceRows] # sum up all neighbouring uTrace contributions

            # local transmission conditions
            # temp = self.bottomLeft @ uBlock
            send = [None]*self.size
            for j, (ri,ci) in self.nbr.items():
                send[j] = self.T[np.ix_(ri,ci)] @ uTrace[ci] - self.bottomLeft[ri,:] @ uBlock
            recv = self.comm.alltoall(send)
            rhsTrace = np.zeros(uTrace.shape)
            for j, (ri,ci) in self.nbr.items():
                rhsTrace[ri] += recv[j]
            rhsTrace += self.rhsTrace[self.traceRows]
            rhsTrace -= rhsOffDiagonal

            u = lu_solve(lu, np.concatenate((self.rhsBlock, rhsTrace))) # solve the (restricted) global system
            uBlock, uTrace = self.split(u) # store new solutions

            res = self.formResidual(uBlock, uTrace) # update residual
            counter+=1 # increment counter
            if self.rank==0:
                print(f"Iteration: {counter}, Residual: {res}", flush=True)

        # average uTrace over all neighbouring processes
        uTraceGlobal = self.globalizeUTrace(uTrace)
        return uBlock, uTraceGlobal