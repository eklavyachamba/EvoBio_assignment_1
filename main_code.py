# Name- Eklavya Chauhan, Roll no- 2311067
#This part plots genotypic frequencies against two alleles (third one is fixed)
import numpy as np
import matplotlib.pyplot as plt

# Consistent color scheme for all genotypes
colors = {"AA": "blue", "BB": "red", "CC": "green", "AB": "orange", "AC": "purple", "BC": "brown"}

# Case 1: p fixed, vary q (so r = 1 - p - q)
p = 0.4
q = np.linspace(0, 1-p, 200)
r = 1 - p - q

f_AA = p**2 * np.ones_like(q)
f_BB = q**2
f_CC = r**2
f_AB = 2*p*q
f_AC = 2*p*r
f_BC = 2*q*r

plt.figure(figsize=(8,5))
plt.plot(q, f_AA, label="AA (p²)", color=colors["AA"])
plt.plot(q, f_BB, label="BB (q²)", color=colors["BB"])
plt.plot(q, f_CC, label="CC (r²)", color=colors["CC"])
plt.plot(q, f_AB, label="AB (2pq)", color=colors["AB"])
plt.plot(q, f_AC, label="AC (2pr)", color=colors["AC"])
plt.plot(q, f_BC, label="BC (2qr)", color=colors["BC"])
plt.xlabel("Allele frequency q (with p fixed at 0.4)")
plt.ylabel("Genotype frequency")
plt.title("Genotype frequencies when p=0.4 fixed")
plt.legend(); plt.grid(True)
plt.show()


# Case 2: q fixed, vary p (so r = 1 - p - q)
q = 0.3
p = np.linspace(0, 1-q, 200)
r = 1 - p - q

f_AA = p**2
f_BB = q**2 * np.ones_like(p)
f_CC = r**2
f_AB = 2*p*q
f_AC = 2*p*r
f_BC = 2*q*r

plt.figure(figsize=(8,5))
plt.plot(p, f_AA, label="AA (p²)", color=colors["AA"])
plt.plot(p, f_BB, label="BB (q²)", color=colors["BB"])
plt.plot(p, f_CC, label="CC (r²)", color=colors["CC"])
plt.plot(p, f_AB, label="AB (2pq)", color=colors["AB"])
plt.plot(p, f_AC, label="AC (2pr)", color=colors["AC"])
plt.plot(p, f_BC, label="BC (2qr)", color=colors["BC"])
plt.xlabel("Allele frequency p (with q fixed at 0.3)")
plt.ylabel("Genotype frequency")
plt.title("Genotype frequencies when q=0.3 fixed")
plt.legend(); plt.grid(True)
plt.show()

# Case 3: r fixed, vary p (so q = 1 - p - r)

r = 0.2
p = np.linspace(0, 1-r, 200)
q = 1 - p - r

f_AA = p**2
f_BB = q**2
f_CC = r**2 * np.ones_like(p)
f_AB = 2*p*q
f_AC = 2*p*r
f_BC = 2*q*r

plt.figure(figsize=(8,5))
plt.plot(p, f_AA, label="AA (p²)", color=colors["AA"])
plt.plot(p, f_BB, label="BB (q²)", color=colors["BB"])
plt.plot(p, f_CC, label="CC (r²)", color=colors["CC"])
plt.plot(p, f_AB, label="AB (2pq)", color=colors["AB"])
plt.plot(p, f_AC, label="AC (2pr)", color=colors["AC"])
plt.plot(p, f_BC, label="BC (2qr)", color=colors["BC"])
plt.xlabel("Allele frequency p (with r fixed at 0.2)")
plt.ylabel("Genotype frequency")
plt.title("Genotype frequencies when r=0.2 fixed")
plt.legend(); plt.grid(True)
plt.show()

"======================================================="

#This part plots the 3-D plots with two alleles as axes
import numpy as np
import matplotlib.pyplot as plt

# Make a grid of p and q values
p = np.linspace(0, 1, 100)
q = np.linspace(0, 1, 100)
P, Q = np.meshgrid(p, q)
R = 1 - P - Q

# Mask invalid regions where r < 0
mask = R >= 0

# Genotype frequencies
f_AA = np.where(mask, P**2, np.nan)
f_BB = np.where(mask, Q**2, np.nan)
f_CC = np.where(mask, R**2, np.nan)
f_AB = np.where(mask, 2*P*Q, np.nan)
f_AC = np.where(mask, 2*P*R, np.nan)
f_BC = np.where(mask, 2*Q*R, np.nan)

genotypes = [
    ("AA (p²)", f_AA),
    ("BB (q²)", f_BB),
    ("CC (r²)", f_CC),
    ("AB (2pq)", f_AB),
    ("AC (2pr)", f_AC),
    ("BC (2qr)", f_BC),
]

# Plot each genotype as a 3D surface
fig = plt.figure(figsize=(18, 12))

for i, (title, F) in enumerate(genotypes, 1):
    ax = fig.add_subplot(2, 3, i, projection="3d")
    ax.plot_surface(P, Q, F, cmap="viridis", edgecolor="none", alpha=0.9)
    ax.set_xlabel("p")
    ax.set_ylabel("q")
    ax.set_zlabel("Genotype frequency")
    ax.set_title(title)

plt.suptitle("Hardy–Weinberg Genotype Frequencies (p+q+r=1)", fontsize=16)
plt.tight_layout(rect=[0,0,1,0.96])
plt.show()