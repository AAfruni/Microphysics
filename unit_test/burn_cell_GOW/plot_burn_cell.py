import argparse

import matplotlib.pyplot as plt
from matplotlib import ticker
import numpy as np
plt.rc('text', usetex=True) #for latex style plots


def doit(state_file, xmin, n_plot, outfile):

    data = np.genfromtxt(state_file, names=True)    

    # find the keys of the most abundant species
    maxX = {}
    for k in data.dtype.names:
        if k in ["Time", "Tgas"]:
            continue
        maxX[k] = data[k].max()

    #abundant = [k for k, v in sorted(maxX.items(), key=lambda item: item[1])][::-1]

    #For the moment I'm only interested in these species for comparison with GOW17
    abundant = ['CO', 'Carbon', 'Cp', 'H3p', 'OH', 'CH', 'HEp']

    fig , (ax1, ax2) = plt.subplots(2, 1, sharex=True)

    ax1.plot(data["Time"], data["Tgas"])

    # the first time point is t = 0, which doesn't work well
    # on a logscale for x, so we use symlog to transition
    # to log at the second time point
    ax1.set_xscale("symlog", linthresh=data["Time"][1])
    ax1.grid(ls=":")

    ax1.set_ylabel("temperature [K]")
    ax1.yaxis.set_major_formatter(ticker.ScalarFormatter(useMathText=True))

    # now the species
    for n in range(n_plot):
        ax2.plot(data["Time"], data[abundant[n]]/data['NumberDensity'], label=abundant[n])

    ax2.set_xscale("symlog", linthresh=data["Time"][1])
    ax2.set_yscale("log")
    ax2.set_ylim(xmin, 1e-2)
    ax2.grid(ls=":")

    ax2.set_xlabel("time (s)")
    ax2.set_ylabel("Abundance")

    ax2.legend(fontsize="small")

    fig.tight_layout()

    fig.set_size_inches(6, 7)

    fig.savefig(outfile)


    ### Making plots for comparison with GOW17 paper ###

    time = data["Time"]
    CO = data["CO"]/data['NumberDensity']
    Carbon = data["Carbon"]/data['NumberDensity']
    Cp = data["Cp"]/data['NumberDensity']
    H3p = data["H3p"]/data['NumberDensity']
    OH = data["OH"]/data['NumberDensity']
    CH = data["CH"]/data['NumberDensity']
    HEp = data["HEp"]/data['NumberDensity']

    ###Not taking the end time because at the end the densities increase dramatically
    CO = CO[time < 5e13]
    CO = CO[-1]
    Cp = Cp[time < 5e13]
    Cp = Cp[-1]
    H3p = H3p[time < 5e13]
    H3p = H3p[-1]
    OH = OH[time < 5e13]
    OH = OH[-1]
    CH = CH[time < 5e13]
    CH = CH[-1]
    HEp = HEp[time < 5e13]
    HEp = HEp[-1]
    Carbon = Carbon[time < 5e13]
    Carbon = Carbon[-1]

    print('Final CO abundance at 5e13s:', CO)
    print('Final Cp abundance at 5e13s:', Cp)
    print('Final H3p abundance at 5e13s:', H3p)
    print('Final OH abundance at 5e13s:', OH)
    print('Final CH abundance at 5e13s:', CH)
    print('Final HEp abundance at 5e13s:', HEp)
    print('Final Carbon abundance at 5e13s:', Carbon)

    #np.save('Abundances/GOW_abundances_av01_n100_xi17.npy', [CO, Cp, H3p, OH, CH, HEp, Carbon])

    ab_av01_n100 = np.load('Abundances/GOW_abundances_av01_n100.npy')
    ab_av02_n100 = np.load('Abundances/GOW_abundances_av02_n100.npy') 
    ab_av03_n100 = np.load('Abundances/GOW_abundances_av03_n100.npy')
    ab_av04_n100 = np.load('Abundances/GOW_abundances_av04_n100.npy')
    ab_av05_n100 = np.load('Abundances/GOW_abundances_av05_n100.npy')
    ab_av06_n100 = np.load('Abundances/GOW_abundances_av06_n100.npy')
    ab_av07_n100 = np.load('Abundances/GOW_abundances_av07_n100.npy')
    ab_av08_n100 = np.load('Abundances/GOW_abundances_av08_n100.npy')
    ab_av09_n100 = np.load('Abundances/GOW_abundances_av09_n100.npy')
    ab_av1_n100 = np.load('Abundances/GOW_abundances_av1_n100.npy')
    ab_av1_5_n100 = np.load('Abundances/GOW_abundances_av1_5_n100.npy')
    ab_av2_n100 = np.load('Abundances/GOW_abundances_av2_n100.npy')
    ab_av3_n100 = np.load('Abundances/GOW_abundances_av3_n100.npy')
    ab_av4_n100 = np.load('Abundances/GOW_abundances_av4_n100.npy')
    ab_av5_n100 = np.load('Abundances/GOW_abundances_av5_n100.npy')
    ab_av6_n100 = np.load('Abundances/GOW_abundances_av6_n100.npy')

    ab_av01_n100_xi17 = np.load('Abundances/GOW_abundances_av01_n100_xi17.npy')
    ab_av02_n100_xi17 = np.load('Abundances/GOW_abundances_av02_n100_xi17.npy') 
    ab_av03_n100_xi17 = np.load('Abundances/GOW_abundances_av03_n100_xi17.npy')
    ab_av04_n100_xi17 = np.load('Abundances/GOW_abundances_av04_n100_xi17.npy')
    ab_av05_n100_xi17 = np.load('Abundances/GOW_abundances_av05_n100_xi17.npy')
    ab_av06_n100_xi17 = np.load('Abundances/GOW_abundances_av06_n100_xi17.npy')
    ab_av07_n100_xi17 = np.load('Abundances/GOW_abundances_av07_n100_xi17.npy')
    ab_av08_n100_xi17 = np.load('Abundances/GOW_abundances_av08_n100_xi17.npy')
    ab_av09_n100_xi17 = np.load('Abundances/GOW_abundances_av09_n100_xi17.npy')
    ab_av1_n100_xi17 = np.load('Abundances/GOW_abundances_av1_n100_xi17.npy')
    ab_av1_5_n100_xi17 = np.load('Abundances/GOW_abundances_av1_5_n100_xi17.npy')
    ab_av2_n100_xi17 = np.load('Abundances/GOW_abundances_av2_n100_xi17.npy')
    ab_av3_n100_xi17 = np.load('Abundances/GOW_abundances_av3_n100_xi17.npy')
    ab_av4_n100_xi17 = np.load('Abundances/GOW_abundances_av4_n100_xi17.npy')
    ab_av5_n100_xi17 = np.load('Abundances/GOW_abundances_av5_n100_xi17.npy')
    ab_av6_n100_xi17 = np.load('Abundances/GOW_abundances_av6_n100_xi17.npy')

    ab_av01_n1000 = np.load('Abundances/GOW_abundances_av01_n1000.npy')
    ab_av02_n1000 = np.load('Abundances/GOW_abundances_av02_n1000.npy') 
    ab_av03_n1000 = np.load('Abundances/GOW_abundances_av03_n1000.npy')
    ab_av04_n1000 = np.load('Abundances/GOW_abundances_av04_n1000.npy')
    ab_av05_n1000 = np.load('Abundances/GOW_abundances_av05_n1000.npy')
    ab_av06_n1000 = np.load('Abundances/GOW_abundances_av06_n1000.npy')
    ab_av07_n1000 = np.load('Abundances/GOW_abundances_av07_n1000.npy')
    ab_av08_n1000 = np.load('Abundances/GOW_abundances_av08_n1000.npy')
    ab_av09_n1000 = np.load('Abundances/GOW_abundances_av09_n1000.npy')
    ab_av1_n1000 = np.load('Abundances/GOW_abundances_av1_n1000.npy')
    ab_av1_5_n1000 = np.load('Abundances/GOW_abundances_av1_5_n1000.npy')
    ab_av2_n1000 = np.load('Abundances/GOW_abundances_av2_n1000.npy')
    ab_av3_n1000 = np.load('Abundances/GOW_abundances_av3_n1000.npy')
    ab_av4_n1000 = np.load('Abundances/GOW_abundances_av4_n1000.npy')
    ab_av5_n1000 = np.load('Abundances/GOW_abundances_av5_n1000.npy')
    ab_av6_n1000 = np.load('Abundances/GOW_abundances_av6_n1000.npy')

    #combined = np.vstack([ab_av01_n100, ab_av02_n100, ab_av03_n100, ab_av04_n100, ab_av05_n100, 
    #                      ab_av06_n100, ab_av07_n100, ab_av08_n100, ab_av09_n100, ab_av1_n100
    #                      , ab_av1_5_n100, ab_av2_n100, ab_av3_n100, ab_av4_n100, ab_av5_n100, ab_av6_n100])

    combined = np.vstack([ab_av01_n100_xi17, ab_av02_n100_xi17, ab_av03_n100_xi17, ab_av04_n100_xi17, ab_av05_n100_xi17, 
                          ab_av06_n100_xi17, ab_av07_n100_xi17, ab_av08_n100_xi17, ab_av09_n100_xi17, ab_av1_n100_xi17
                          , ab_av1_5_n100_xi17, ab_av2_n100_xi17, ab_av3_n100_xi17, ab_av4_n100_xi17, ab_av5_n100_xi17, ab_av6_n100_xi17])

    #combined = np.vstack([ab_av01_n1000, ab_av02_n1000, ab_av03_n1000, ab_av04_n1000, ab_av05_n1000, 
    #                      ab_av06_n1000, ab_av07_n1000, ab_av08_n1000, ab_av09_n1000, ab_av1_n1000
    #                      , ab_av1_5_n1000, ab_av2_n1000, ab_av3_n1000, ab_av4_n1000, ab_av5_n1000, ab_av6_n1000])

    av = [0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 1.0, 1.5,2.0, 3.0, 4.0, 5, 6]

    colors = ['purple', 'olive', 'green', 'blue', 'cyan', 'black', 'red']

    species = [r'$\rm{CO}$', r'$\rm{C}^+$', r'$\rm{H}_3^+$', r'$\rm{OH}$', r'$\rm{CH}$', r'$\rm{He}^+$', r'$\rm{C}$']
    plt.figure(figsize=(6.5,9.5))
    for i in range(len(species)):
        plt.plot(av, combined[:, i], marker='o', label=species[i], color=colors[i])
    plt.xscale('log')
    plt.yscale('log')
    plt.xlabel(r'$A_{V}$',fontsize=16)
    plt.ylim(1e-12, 4e-4)
    plt.ylabel(r'$\mathrm{Abundance}$', fontsize=16)
    plt.tick_params(axis='both', which='major', labelsize=14)
    plt.legend(fontsize=14)
    plt.title(r'$n = 100\ \rm{cm}^{-3},\ \xi_{\rm{H}}=1\times10^{-17}\ \rm{s}^{-1}\ \rm{H}^{-1}$', fontsize=16)
    plt.show()



if __name__ == "__main__":

    parser = argparse.ArgumentParser()
    parser.add_argument("--xmin", type=float, default=1.e-10,
                        help="cutoff value for mass fractions")
    parser.add_argument("-n", type=int, default=5,
                        help="number of species to plot (most abundant shown)")
    parser.add_argument("-o", type=str, default="state.png",
                        help="name of plot output file")
    parser.add_argument("state_file", type=str, nargs=1,
                        help="burn cell state history file")

    args = parser.parse_args()

    doit(args.state_file[0], args.xmin, args.n, args.o)
