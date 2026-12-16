import numpy as np
def random_example(seed,k=5,n=128):
    rng=np.random.default_rng(seed)
    j=np.arange(n);t=j*2*np.pi/n
    base=1.15+.28*np.cos(3*t+rng.uniform(0,6))+.16*np.sin(5*t+rng.uniform(0,6))
    layers=[base]
    for h in range(1,k):
        layers.append(layers[-1]+.51+.16*np.sin(rng.integers(2,6)*t+rng.uniform(0,6))+.10*np.cos(6*t+rng.uniform(0,6)))
    result=[]
    for h,row in enumerate(layers):
        visible=rng.random(n)>.075
        for _ in range(4):
            visible[(rng.integers(n)+np.arange(rng.integers(2,16)))%n]=False
        for x in np.flatnonzero(visible):
            for rr in row[x]+rng.uniform(-.025,.025,size=rng.integers(1,5)):
                result.append((x,rr,h+1))
    rng.shuffle(result)
    return np.array(result).T

