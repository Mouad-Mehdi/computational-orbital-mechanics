import matplotlib.pyplot as plt
import numpy as np

# An implementing Euler's method 
def euler(f, a, b, h, initial):
    t = a
    state = initial.copy()
    points = []
    times = []
    while t < b :
        points.append(state)
        times.append(t)
        state = state + h*f(t,state)
        t = t + h
    return np.array(times), np.array(points)


# An implementation of RK4 :
def rk4(f,a,b,h,initial):
    t = a
    state = initial.copy()
    points = []
    times = []
    while t < b :
        points.append(state)
        times.append(t)
        k1 = f(t, state)
        k2 = f(t + h/2, state + (h/2) * k1)
        k3 = f(t + h/2, state + (h/2) * k2)
        k4 = f(t + h, state + h*k3)
        state = state + (h/6)*(k1 +2*k2 + 2*k3 + k4)
        t = t + h
    return np.array(times), np.array(points)



