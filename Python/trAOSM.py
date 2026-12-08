# trace-AOSM -- basic version of multi-subdomain AOSM
# We assume that input is the blocks of the larger matrix, with the trace already identified.

import numpy as np

# for an eventual sparse version
from scipy.sparse.linalg import spsolve
from scipy import sparse

from mpi4py import MPI

from AOSM import AOSM

class trAOSM(AOSM):
    def setup(self):
        self.T0 = np.zeros((self.sizeTrace, self.sizeTrace)) # initial T matrix
        self.T = self.T0.copy()

    def form_uf(self):
        # form initial guesses for u and the RHS function f
        mod = np.linalg.solve(self.block, self.rhsBlock)
        rhsMod = np.dot(self.bottomLeft, mod)
        # modify RHS
        rhsModTotal = np.zeros(self.sizeTrace)
        self.comm.Allreduce(rhsMod, rhsModTotal, op=MPI.SUM)
        ftri = self.rhsTrace - rhsModTotal + 2*rhsMod

        # initial guesses
        # uit = ftri
        ut = np.random.rand(self.sizeTrace) # random initial guess for the trace
        ui = -np.linalg.solve(self.block, self.topRight @ ut)
        f = np.concatenate((self.rhsBlock, ftri - self.bottomLeft @ ui + self.T0 @ ut))
        return ui, ut, f

    def formResidual(self, uBlock, uTrace):
        rtrTotal = -np.matmul(self.bottomLeft, uBlock)
        rtrTrace = -np.matmul(self.trace, uTrace)
        self.comm.Allreduce(MPI.IN_PLACE, rtrTotal, op=MPI.SUM)
        self.comm.Allreduce(MPI.IN_PLACE, rtrTrace, op=MPI.SUM)
        rtr = self.rhsTrace + rtrTotal + rtrTrace/self.size
        return np.linalg.norm(rtr)

    def formS(self):
        # gather all T matrices from all processes
        T = np.zeros((self.sizeTrace, self.sizeTrace)) # initialize T matrix for summation
        self.comm.Allreduce(self.T, T, op=MPI.SUM) # gather T matrices from all processes
        return T - self.T # update S matrices for each block

    def formRHS(self,uBlock,uTrace):
        # build right hand side
        rhsTraceTotal = np.zeros(self.sizeTrace)
        rhsTraceTotal = np.matmul(self.T, uTrace) - np.matmul(self.bottomLeft, uBlock)
        self.comm.Allreduce(MPI.IN_PLACE, rhsTraceTotal, op=MPI.SUM)
        rhsTraceTotal += self.rhsTrace
        rhsTrace = rhsTraceTotal - (np.matmul(self.T, uTrace) - np.matmul(self.bottomLeft, uBlock))
        return rhsTrace

    def globalizeUTrace(self,uTrace):
        # generate the final trace solution by averaging across processes
        self.comm.Allreduce(MPI.IN_PLACE, uTrace, op=MPI.SUM) # gather the averaged trace solution across processes
        uTrace /= self.size # average the trace solution across all processes
        return uTrace