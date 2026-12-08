"""Optional compiled SU(2) heat-bath for finite Wilson simulations.

Requires a C++ compiler only when this backend is built. The slower NumPy
implementation remains a portable reference. Neither gives a mixing certificate.
"""
from ctypes import CDLL, POINTER, c_double, c_int, c_uint64, c_void_p
from functools import lru_cache
from pathlib import Path
import hashlib
import math
import operator
import os
import platform
import shutil
import stat
import subprocess
import sys
import tempfile
import numpy as np

_DP = POINTER(c_double)
_IP = POINTER(c_int)


@lru_cache(maxsize=1)
def build_backend():
    """Build or load an atomic process-safe, per-user cache."""
    src = Path(__file__).with_suffix(".cc")
    compiler = shutil.which(os.environ.get("CXX", "c++"))
    if compiler is None:
        raise RuntimeError("optional FastSU2 backend requires a C++ compiler (CXX)")
    flags = ["-O3", "-std=c++17", "-fPIC", "-dynamiclib" if sys.platform=="darwin" else "-shared"]
    fingerprint = hashlib.sha256(src.read_bytes()+
        repr((compiler,flags,sys.platform,platform.machine())).encode()).hexdigest()[:24]
    # Atomic replacement avoids loading a partially written shared library.
    cache = Path(tempfile.gettempdir()) / ("infinite-cube-su2-"+str(os.getuid()))
    cache.mkdir(mode=0o700,exist_ok=True)
    info=cache.lstat()
    if not stat.S_ISDIR(info.st_mode) or info.st_uid!=os.getuid() or info.st_mode & 0o022:
        raise RuntimeError("unsafe native backend cache directory")
    dest = cache / (fingerprint+".so")
    if not dest.exists():
        fd,name=tempfile.mkstemp(suffix=".so",dir=cache)
        os.close(fd)
        try:
            subprocess.run([compiler,*flags,str(src),"-o",name],
                           check=True,capture_output=True)
            os.replace(name,dest)
        except subprocess.CalledProcessError as e:
            raise RuntimeError("optional FastSU2 compilation failed: "+e.stderr.decode(errors="replace")) from e
        finally:
            Path(name).unlink(missing_ok=True)
    lib = CDLL(str(dest))
    signs = {
        "new": ([_IP,c_double,c_double,c_uint64,c_int],c_void_p),
        "free": ([c_void_p],None), "sweep": ([c_void_p,c_int],None),
        "score": ([c_void_p],c_double), "modes": ([c_void_p,c_int,_DP],c_int),
        "swap": ([c_void_p,c_void_p],None),
        "get": ([c_void_p,_DP],None), "set": ([c_void_p,_DP],None),
        "staple": ([c_void_p,c_int,_DP],None),
    }
    for name,(argtypes,restype) in signs.items():
        f=getattr(lib,"fs_"+name)
        f.argtypes=argtypes
        f.restype=restype
    return lib


class FastSU2:
    def __init__(self, shape, beta, seed=0, hot=False, *, beta_temporal=None, beta_spatial=None):
        shape=tuple(map(operator.index,shape))
        if len(shape)!=4 or any(x<2 or x%2 for x in shape) or math.prod(shape)>65536:
            raise ValueError("four even extents at least 2, at most 65536 total sites")
        if (beta_temporal is None)!=(beta_spatial is None):
            raise ValueError("provide both directional couplings")
        bt,bs=(beta,beta) if beta_temporal is None else (beta_temporal,beta_spatial)
        bt,bs=float(bt),float(bs)
        if not all(math.isfinite(x) and 0<=x<=1e6 for x in (bt,bs)):
            raise ValueError("couplings must be finite and in [0,1e6]")
        seed=operator.index(seed)
        if not 0<=seed<2**64: raise ValueError("expected a uint64 seed")
        self.shape,self.volume=shape,math.prod(shape)
        self.lib=build_backend()
        self._state=self.lib.fs_new((c_int*4)(*shape),bt,bs,seed,hot)
        if not self._state: raise MemoryError("could not allocate native lattice")

    def __del__(self):
        state=getattr(self,"_state",None)
        if state:
            self._state=None
            self.lib.fs_free(state)

    def sweep(self,n=1):
        n=operator.index(n)
        if not 0<=n<=2**31-1: raise ValueError("invalid sweep count")
        self.lib.fs_sweep(self._state,n)
        return 1.

    def score(self):
        """Sum of normalized traces of all oriented positive-plane plaquettes."""
        return self.lib.fs_score(self._state)

    def zero_modes(self,width):
        width=operator.index(width)
        if not 1<=width<min(self.shape[1:]):
            raise ValueError("invalid spatial square width")
        out=np.empty((self.shape[0],3))
        if not self.lib.fs_modes(self._state,width,out.ctypes.data_as(_DP)):
            raise MemoryError("could not allocate native square paths")
        return out

    def swap(self,other):
        if not isinstance(other,FastSU2) or self.shape!=other.shape:
            raise ValueError("replica swap needs the same lattice shape")
        self.lib.fs_swap(self._state,other._state)

    def staple_quaternions(self, direction):
        direction=operator.index(direction)
        if not 0<=direction<=3:
            raise ValueError("invalid lattice direction")
        result=np.empty((*self.shape,4))
        self.lib.fs_staple(self._state,direction,result.ctypes.data_as(_DP))
        return result

    def quaternions(self):
        result=np.empty((*self.shape,4,4))
        self.lib.fs_get(self._state,result.ctypes.data_as(_DP))
        return result

    def set_quaternions(self,field):
        q=np.ascontiguousarray(field,dtype=np.float64)
        if q.shape!=(*self.shape,4,4) or not np.allclose(np.sum(q*q,axis=-1),1,rtol=0,atol=1e-10):
            raise ValueError("expected unit quaternions throughout the link field")
        self.lib.fs_set(self._state,q.ctypes.data_as(_DP))
