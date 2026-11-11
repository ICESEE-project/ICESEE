import numpy as np
import pytest
from src.EnKF.letkf import LETKFProducts, analyze, taper_weights

@pytest.mark.parametrize('n',[2,5,12])
def test_independent_kalman(n):
    rng=np.random.default_rng(n)
    x=rng.normal(size=(4,n)); h=rng.normal(size=(3,4)); y=rng.normal(size=3)
    v=np.array([.1,2,5]); hx=h@x
    p=np.atleast_2d(np.cov(x)); k=np.linalg.solve(h@p@h.T+np.diag(v),h@p).T
    expected=x.mean(1)+k@(y-hx.mean(1)); covariance=p-k@h@p
    xa=analyze(x,hx,y,v)
    np.testing.assert_allclose(xa.mean(1),expected,atol=1e-12)
    np.testing.assert_allclose(np.cov(xa),covariance,atol=1e-12)

@pytest.mark.parametrize('kind',['empty','zero_h','zero_weights'])
def test_identity(kind):
    x=np.random.default_rng(5).normal(size=(6,5)); y=np.zeros((3,5)); d=np.ones(3); v=np.ones(3); w=np.ones(3)
    if kind=='empty': y=y[:0]; d=d[:0]; v=v[:0]; w=w[:0]
    if kind=='zero_weights': y=x[:3]; w*=0
    np.testing.assert_allclose(analyze(x,y,d,v,w),x,atol=1e-13)

def test_zero_innovation_and_chunking():
    x=np.random.default_rng(9).normal(size=(8,5)); hx=x[:3]**2; v=np.ones(3); d=hx.mean(1)
    p=LETKFProducts.zeros(5)
    for i in range(3): p.add_chunk(hx[i:i+1],d[i:i+1],v[i:i+1])
    t=p.transform(); xa=analyze(x,hx,d,v)
    np.testing.assert_allclose(x@t,xa,atol=1e-12)
    np.testing.assert_allclose(t.sum(0),1,atol=1e-12)
    np.testing.assert_allclose(xa.mean(1),x.mean(1),atol=1e-12)
    assert np.trace(np.cov(xa)) < np.trace(np.cov(x))
    np.testing.assert_allclose(t,t.T,atol=1e-12) # zero mean weights

@pytest.mark.parametrize('v',[0,-1,np.nan,np.inf])
def test_invalid_variance(v):
    with pytest.raises(ValueError): analyze(np.ones((2,3)),np.ones((1,3)),[0],[v])

def test_taper():
    w=taper_weights(np.array([0,.25,.5,.75,1,2]),1)
    assert w[0]==1 and w[-1]==w[-2]==0
    assert np.all(np.diff(w)<=0)
    np.testing.assert_allclose(w[2],5/24)

def test_zero_spread():
    x=np.ones((4,5)); np.testing.assert_allclose(analyze(x,x[:2],[9,8],[1,1]),x)


def test_weighted_independent_kalman():
    rng=np.random.default_rng(80); x=rng.normal(size=(4,7)); h=rng.normal(size=(3,4))
    y=rng.normal(size=3); variance=np.array([.1,2.,8.]); w=np.array([.2,.8,0.])
    p=np.cov(x); hs=h[:2]; effective_r=np.diag(variance[:2]/w[:2])
    gain=np.linalg.solve(hs@p@hs.T+effective_r, hs@p).T
    xa=analyze(x,h@x,y,variance,w)
    np.testing.assert_allclose(xa.mean(1),x.mean(1)+gain@(y[:2]-hs@x.mean(1)),atol=1e-12)
    np.testing.assert_allclose(np.cov(xa),p-gain@hs@p,atol=1e-12)

@pytest.mark.parametrize('variance',[1e-8,1e8])
def test_rank_deficient_extreme_variance(variance):
    x=np.random.default_rng(91).normal(size=(3,8)); hx=np.tile(x[:1],(4,1))
    xa=analyze(x,hx,np.zeros(4),np.full(4,variance))
    assert np.isfinite(xa).all()
    assert np.linalg.eigvalsh(np.cov(xa)).min() > -1e-12
