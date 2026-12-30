import numpy as np
import matplotlib.pyplot as plt
from matplotlib.animation import FuncAnimation

# =========================================================
# BRUSSELATOR REACTION-DIFFUSION MODEL
# Modernized from Claude Aflalo's BASIC implementation
# =========================================================

# -------- Parameters from original code --------

A = 1.5
B = 4.1

k1 = 1.0
k2 = 1.0
k3 = 1.0
k4 = 1.0

difx = 1.0
dify = 4.0

# Grid size
NX = 100
NY = 100

# Numerical settings
dt = 0.01
steps_per_frame = 5

# =========================================================
# Steady state
# =========================================================

Xss = k1 * A / k4
Yss = k2 * k4 * B / (k1 * k3 * A)

print("Steady state")
print("Xss =", Xss)
print("Yss =", Yss)

# =========================================================
# Initial conditions
# =========================================================

X = np.full((NY, NX), Xss)
Y = np.full((NY, NX), Yss)

# Random perturbation

mask = np.random.random((NY, NX)) < 0.2

X[mask] += 0.5 * Xss

# =========================================================
# Laplacian with periodic boundaries (torus)
# =========================================================

def laplacian(Z):

    return (
        np.roll(Z, 1, axis=0) +
        np.roll(Z,-1, axis=0) +
        np.roll(Z, 1, axis=1) +
        np.roll(Z,-1, axis=1)
        - 4.0 * Z
    )

# =========================================================
# One simulation step
# =========================================================

def evolve(X, Y):

    DX = difx * laplacian(X)
    DY = dify * laplacian(Y)

    RX = (
        k1*A
        - k2*B*X
        + k3*X*X*Y
        - k4*X
    )

    RY = (
        k2*B*X
        - k3*X*X*Y
    )

    X += dt * (DX + RX)
    Y += dt * (DY + RY)

    X[X < 0] = 0
    Y[Y < 0] = 0

    return X, Y

# =========================================================
# Stability diagnostics
# =========================================================

axx = k2*B - k4
axy = k3*k1*k1*A*A/(k4*k4)

ayx = -k2*B
ayy = -k3*k1*k1*A*A/(k4*k4)

trace = axx + ayy
det = axx*ayy - axy*ayx

print()
print("Temporal stability")
print("trace =", trace)
print("determinant =", det)

if trace < 0 and det > 0:
    print("Locally stable")
else:
    print("Oscillatory / unstable")

# =========================================================
# Visualization
# =========================================================

fig, ax = plt.subplots(figsize=(8, 8))

image = ax.imshow(
    X,
    cmap="viridis",
    interpolation="nearest",
    vmin=0,
    vmax=max(2*Xss, 5)
)

title = ax.set_title("Brusselator")

plt.colorbar(image)

# =========================================================
# Animation
# =========================================================

def update(frame):

    global X
    global Y

    for _ in range(steps_per_frame):
        X, Y = evolve(X, Y)

    image.set_data(X)

    title.set_text(
        f"Brusselator   frame={frame}   "
        f"Xmean={X.mean():.3f}   "
        f"Ymean={Y.mean():.3f}"
    )

    return image,

ani = FuncAnimation(
    fig,
    update,
    interval=30,
    blit=False
)

plt.show()