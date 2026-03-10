#!/bin/env python

import numpy as np
import matplotlib.pyplot as plt

data = np.loadtxt("debug_slice.csv", delimiter=",")

plt.imshow(data, origin="lower", cmap="viridis")
plt.colorbar(label="T")
plt.title("Temperature slice")
plt.tight_layout()

plt.savefig("debug_slice.png", dpi=200)