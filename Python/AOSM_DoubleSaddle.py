import numpy as np
import SPS # currently not written

from mpi4py import MPI

# init class for AOSM
class DSP:
    def __init__(self, H, R, J, rhsH, rhsR, sub_comm):
        # sub_comm is the split communicator for the two ranks that form this subproblem
        # R, J and rhsR differ between the two ranks
        # note that the DSP system is denoted [H, J'; J, R], which is backwards from other AOSM reps
        self.comm = sub_comm
        self.rank = sub_comm.Get_rank()

        # H block remains the same across both ranks
        self.sizeH = np.shape(H)[0] # size of H
        self.H = H
        self.rhsH = rhsH

        # R and J blocks differ between the two ranks
        self.sizeR = np.shape(R)[0] # size of R
        self.R = R
        self.J = J # this is the bottom left block of the DSP system, wit H top left and R bottom right
        self.rhsR = rhsR
    
    def setup(self):
        self.T0 = np.zeros_like(self.H)
        self.T = self.T0.copy()
        self.S = np.zeros_like(self.H)
        self.WH = []
        self.WR = []
        self.V = []
        self.ZH = []
        self.ZR = []

    def formT(self):
        T = self.T0.copy()
        for i in range(len(self.WH)):
            T -= np.outer(self.V[i], self.WH[i])
        return T

    def initGuess(self):
        u0 = np.random.rand((self.sizeH+self.sizeR,))
        return u0

    # set up SPS solver for faster use?

    def formRHS(self, uJ):
        uK = self.comm.sendrecv(uJ, dest=1-self.rank, source=1-self.rank)
        rhsJ = np.dot(self.WH[-1], uK - uJ) * self.V[-1]
        rhsK = self.comm.sendrecv(rhsJ, dest=1-self.rank, source=1-self.rank)
        return rhsK

    def main(self, tol, maxit):

        # initial guess
        u0 = DSP.initGuess()
        uH = u0[:self.sizeH]
        uR = u0[self.sizeH:]
        send = self.rhsH + self.T0 @ uH - self.J.T @ uR
        rhsH = self.comm.sendrecv(send, dest=1-self.rank, source=1-self.rank)
        u = SPS.solve(self.H,self.R,self.J,rhsH,self.rhsR)

        # difference vectors
        dH = u[:self.sizeH] - uH
        dR = u[self.sizeH:] - uR
        uH += dH
        uR += dR
        a = np.linalg.norm(dH)
        self.WH.append(dH/a)
        self.WR.append(dR/a)
        self.V.append(-self.J @ self.WR[0] + self.T0 @ self.WH[0])

        # main loop for MGS orthogonalization
        while a > tol and len(self.WH) < maxit:
            rhsH = self.formRHS(uR)
            z = SPS.solve(self.H,self.R,self.J,rhsH,np.zeros_like(self.rhsR))
            self.ZH.append(z[:self.sizeH])
            self.ZR.append(z[self.sizeH:])
            k = len(self.WH)

            Zt = np.column_stack(self.ZH)
            Z = np.vstack((np.column_stack(self.ZR),Zt))
            d = Z @ np.linalg.solve(np.eye(k) - np.column_stack(self.WH).T @ Zt, np.eye(k)[:,-1])
            
            dH = d[:self.sizeH]
            dR = d[self.sizeH:]
            uH += a*dH
            uR += a*dR
            a = a * MGS(self.WH, self.WR, self.V, dH, dR, self.J) # need to change this for symmetric version

        return uH, uR, len(self.WH), a
        

# split system into subproblems

# initial solve
# calc difference vectors
# orthogonalize
# update transmission conditions