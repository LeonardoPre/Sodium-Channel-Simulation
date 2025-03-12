
from dataclasses import dataclass
import numpy as np



@dataclass
class InitState:
    n: np.ndarray[float]
    h: np.ndarray[float]
    v: np.ndarray[float]
    bis: np.ndarray[float]
    t: np.ndarray[float]

    def __dict__(self):
        return {
            "n": f'{self.n[0]}',
            "h": f'{self.h[0]}',
            "v": f'{str(self.v[0]).split()[0]} * mV',
            "bis": f'{self.bis[0]}'
        }

    def time(self):
        return self.t


def get_equidistant_numbers(lst, n):
    if n <= 0:
        return []
    if n == 1:
        return [lst[0]]
    step = len(lst) // (n - 1)
    return [lst[i * step] for i in range(n)]


