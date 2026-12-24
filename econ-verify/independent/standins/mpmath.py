"""Decimal stand-in for the four functions used by the archived R30 check."""
import decimal as _d
class _M:
    @property
    def dps(s):return _d.getcontext().prec
    @dps.setter
    def dps(s,n):_d.getcontext().prec=n+5
mp=_M();mpf=lambda x:_d.Decimal(x)
sqrt=lambda x:_d.Decimal(x).sqrt()
log=lambda x:_d.Decimal(x).ln()
