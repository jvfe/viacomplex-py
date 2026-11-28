"""ViaComplex 2: landscape analysis of gene networks (Python rewrite of ViaComplex V1.0, 2009).

Copyright (C) 2009 UFRGS (ViaComplex V1.0: Mauro A. A. Castro, Jose Rybarczyk); the Python rewrite
is distributed under the GNU General Public License, version 3 or (at your option) any later
version. See COPYING.
"""
from importlib.metadata import PackageNotFoundError, version

try:
    __version__ = version("viacomplex")
except PackageNotFoundError:   # running from a source tree without installing
    __version__ = "2.0.0.dev0"
