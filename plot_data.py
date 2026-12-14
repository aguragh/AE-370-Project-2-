"""Read stored sweep data without the compiled extension."""
import numpy as np
from pathlib import Path
DATA=Path(__file__).resolve().parent/'data'


def read(name):
    return np.genfromtxt(DATA/(name+'.csv'),delimiter=',',names=True)


def categories(z):
    # Fixed indifference bands for paired design contrasts.
    dR = z['R'][:-1]-z['R'][-1]
    dS = z['S'][:-1]/z['S'][-1]-1
    a=np.where(dR<0,1,3)+(dS>0)
    return np.where((abs(dR)<=.002)|(abs(dS)<=.01),0,a)


def typed(name):
    return np.genfromtxt(DATA/(name+'.csv'),delimiter=',',names=True,dtype=None,encoding='utf8')


