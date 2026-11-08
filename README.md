# ThesisCodes

This repository contains MATLAB code and numerical results accompanying Chapters 3–6 of a PhD thesis on heterogeneous many-server queueing systems in the Halfin–Whitt heavy-traffic regime. The numerical work examines routing policies, fairness, congestion, and staffing decisions.

## Repository structure

| Directory | Contents |
| --- | --- |
| [Chapter3_4](Chapter3_4/README.md) | Discrete-event simulations of heterogeneous join-the-shortest-queue systems, including policy comparisons and fairness and occupancy profiles. |
| [Chapter5](Chapter5/README.md) | Short-window numerical experiments for fastest-server-first routing in multi-pool systems. |
| [Chapter6](Chapter6/README.md) | Diffusion-based numerical analysis of the cost of fairness, safety staffing, and the value of information. |

## Reproducing the numerical results

The code is written in MATLAB. Each chapter directory has its own README with the relevant scripts, model settings, and reproduction instructions.

Saved simulation results in Chapters 3–4 and 5 allow the main figures to be recreated without rerunning the computationally intensive discrete-event simulations. Chapter 6 includes saved figures and CSV tables. Its calculations use stationary moments of the limiting diffusion rather than finite-server event simulation.
