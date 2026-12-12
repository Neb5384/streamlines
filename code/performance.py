import pandas as pd
import matplotlib.pyplot as plt
import ast
import numpy as np


#speedup and efficiency------------------------------------------------------------------------------------------------
#data processing-------------------

data_folder = "performance_data/"

df_times = pd.read_csv(data_folder + "time.csv")
#processes, streamlines, re, decomposition, run, total, load, integration, collection, reconstruction, saving

df_times = df_times.groupby(["processes","streamlines","re","decomposition"], as_index=False).mean()   #mean of the times over multiple runs

df_times_strong = df_times[df_times["streamlines"] == 250]  #hardcoded, sorry

#computing Amdhals theoretical maximum
#is computed separately for each re, as integration times can vary wildly between res.
ref_df =  df_times_strong[df_times_strong["processes"] == 1].groupby("re").mean(numeric_only=True)
parallel_fraction = ((ref_df["load"] + ref_df["integration"]) / ref_df["total"])
processes = pd.Series(range(1, 56))

#plotting-----------------------
colors = {
    "Amdhal" : "#F04040",
    "cartesian" : "#4040F0",
}

fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(16, 8))

for re in ("Re5000",): 
    #plot ahmdal
    fraction = parallel_fraction[re]
    amdahl_speedup = 1 / ((1 - fraction) + fraction / processes)
    ax1.plot(processes,amdahl_speedup, label = "Amdhal", color = colors["Amdhal"])
    ax2.plot(processes,amdahl_speedup / processes, label = "Amdhal", color = colors["Amdhal"])

    for decomp in ("cartesian",):
        df = df_times_strong[(df_times_strong["re"] == re) & (df_times_strong["decomposition"] == decomp)]
        ref_time = df[df["processes"] == 1]["total"].item()
        df = df.assign(speedup=ref_time / df["total"])
        df = df.assign(efficiency=ref_time / (df["total"] * df["processes"]))
        ax1.plot(df["processes"], df["speedup"], label = decomp, color = colors[decomp])
        ax2.plot(df["processes"], df["efficiency"], label = decomp, color = colors[decomp])    

fig.suptitle("strong scaling speedup and efficiency accross domain decompositions (Streamlines = 250, Re = 5000)")

ax1.set_title("speedup")
ax2.set_title("efficiency")

ax1.set_xlabel("processes")
ax1.set_ylabel("speedup")
ax2.set_xlabel("processes")
ax2.set_ylabel("efficiency")

ax1.legend()
ax1.grid()
ax2.legend()
ax2.grid()

fig.tight_layout()
fig.savefig("figs/strong_scaling.png")

#load balancing-----------------------------------------------------------------------------------------------------------
#for the load balancing, we only look at a single run as making means would average out some imbalances.
#data processing---------------------------------------------

df_loads = pd.read_csv(data_folder + "loads.csv")
#processes,streamlines,re,decomposition,run,rank,loads

df_loads["loads"] = df_loads["loads"].apply(ast.literal_eval) #interpret the loads string as a list of values

#selcting
num_ranks = 8
sel_df = df_loads[(df_loads["processes"] == num_ranks) & (df_loads["streamlines"] == 250) & (df_loads["re"] == "Re5000") & (df_loads["decomposition"] == "cartesian") & (df_loads["run"] == 0)]

#computing load imbalance factor over time

means = np.stack(sel_df["loads"]).mean(axis=0)  #np.stack + mean for element wise mean https://codegive.com/blog/numpy_element_wise_mean.php
maxs = np.stack(sel_df["loads"]).max(axis=0)
imbalance_factors = maxs / means

#plotting-----------------------
fig, ((ax1, ax2), (ax3, ax4)) = plt.subplots(2, 2, figsize=(16, 8))

ax3.plot(imbalance_factors)

for rank in range(num_ranks):
    ax1.plot(sel_df[sel_df["rank"] == rank]["loads"].item(), label = rank)

fig.suptitle("loads over time accross decompositions (Streamlines = 250, Re = 5000)")

ax1.set_title("Cartesian blocks load per process")
ax1.set_xlabel("time (relative)")
ax1.set_ylabel("load (num streamlines)")
ax1.legend()
ax1.grid()
ax3.set_title("Cartesian blocks imbalance factor (max/avg)")
ax3.set_xlabel("time (relative)")
ax3.set_ylabel("load imbalance (N/A)")
ax3.grid()


fig.tight_layout()
fig.savefig("figs/load_balancing.png")

#interprocess transfers---------------------------------------------------------------------------------------------------------------
#data processing-------------------
df_transfers = pd.read_csv(data_folder + "transfers.csv")
#processes,streamlines,re,decomposition,run,transfers

df_transfers = df_transfers.groupby(["processes","streamlines","re","decomposition"], as_index=False).mean()   #mean of the times over multiple runs
df_transfers = df_transfers[df_transfers["streamlines"] == 250]  #hardcoded, sorry


#plotting----

fig, ax = plt.subplots(figsize=(16, 8))

for re in ("Re5000",):
    for decomp in ("cartesian",):
        df = df_transfers[(df_transfers["re"] == re) & (df_transfers["decomposition"] == decomp)]
        ax.plot(df["processes"],df["transfers"],label = decomp, color = colors[decomp])


ax.set_title("number of transfers accross decompositions")

ax.set_xlabel("processes")
ax.set_ylabel("transfers")

ax.legend()
ax.grid()

fig.tight_layout()
fig.savefig("figs/transfers.png")