import numpy as np
import SPS # currently not written

from mpi4py import MPI
from retrAOSM import retrAOSM

class DSP(retrAOSM):
    def formSys(self, H, R, J):
        return SPS(H, J.T, J, R)

# RE-USE AOSM.py and retrAOSM.py!!!
def main(H, R, J, rhsH, rhsR, sub_comm, tol):
    # J, R and rhsR are different between the two ranks
    solver = DSP(R, H, J.T, J, rhsR, rhsH, sub_comm)
    vR, vH = solver.main(tol, len(rhsH))