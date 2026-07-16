
import mutationpp as mpp
import numpy as np
import matplotlib.pyplot as plt
from cycler import cycler

def runge_kutta4(mix, rhoi, total_energy, dt):
    
    mix.setState(rhoi,total_energy,0)
    wdot_1 = mix.netProductionRates() 

    rhoi += 0.5 * np.multiply(dt, wdot_1)
    mix.setState(rhoi,total_energy,0)
    wdot_2 = mix.netProductionRates() 
    
    rhoi += 0.5 * np.multiply(dt, wdot_2)
    mix.setState(rhoi,total_energy,0)
    wdot_3 = mix.netProductionRates() 
    
    rhoi += np.multiply(dt,wdot_3)
    mix.setState(rhoi,total_energy,0)
    wdot_4 = mix.netProductionRates() 

    return 1./6. * np.multiply(dt, (np.array(wdot_1) + 2 * np.array(wdot_2) + 2 * np.array(wdot_3) + np.array(wdot_4)))

SMALL_SIZE = 12
MEDIUM_SIZE = 14
BIGGER_SIZE = 18

plt.rc('axes', titlesize=SMALL_SIZE)  # fontsize of the axes title
plt.rc('axes', labelsize=MEDIUM_SIZE)  # fontsize of the x and y labels
plt.rc('xtick', labelsize=SMALL_SIZE)  # fontsize of the tick labels
plt.rc('ytick', labelsize=SMALL_SIZE)  # fontsize of the tick labels
cc = cycler('linestyle', ['-', '--', ':', '-.', '-']) * cycler('color', ['r', 'g', 'b', 'm', 'k'])
plt.rc('axes', prop_cycle=cc)

#plt.rc('text', usetex=True)
#plt.rc('font', family='Helvetica')


opts = mpp.MixtureOptions("air_5")

#opts.setThermodynamicDatabase("NASA-9")
opts.setThermodynamicDatabase("RRHO")

#opts.setStateModel("ChemNonEq1T")
opts.setStateModel("ChemNonEqTTv")

print("Mixture species:", opts.getSpeciesDescriptor())

mix = mpp.Mixture("air_5")

mix = mpp.Mixture(opts)
ns = mix.nSpecies()

T = 300
P = 1600
mix.equilibrate(T,P)
rhoi_eq = mix.densities()

Tinit = 4000
#mix.setState(rhoi_eq,Tinit,1)

Tinit_vib = 4000
mix.setState(rhoi_eq,[Tinit, Tinit_vib], 1)

total_energy = mix.mixtureEnergyMass()*mix.density()


time = 0.
time_final = 5e-4
dt = 1.e-6
rhoi = rhoi_eq

y0 = np.divide(rhoi_eq,mix.density())
x0 = mix.convert_y_to_x(y0)

temperature = np.array(mix.T())
temperature_v = np.array(mix.Tv())

mass_fractions = np.array([y0])
mole_fraction =  np.array([x0])
time_reaction = np.array(time)

while (time < time_final):
    #dt = min(dt * 1.0002, 1.e-10)

    drhoi = runge_kutta4(mix, rhoi, total_energy, dt)
    rhoi += drhoi
    time += dt
    mix.setState(rhoi,total_energy,0)
    y = mix.Y()
    x = mix.convert_y_to_x(np.array(y))

    mass_fractions = np.vstack((mass_fractions,[y]))
    mole_fraction =  np.vstack((mole_fraction,[x]))
    
    temperature = np.vstack((temperature,mix.T()))
    temperature_v = np.vstack((temperature_v,mix.Tv()))
    
    time_reaction  = np.vstack((time_reaction,time))

plt.figure()
for i in range(ns):
    plt.plot(time_reaction,mass_fractions[:,i],label=mix.speciesName(i))
ax = plt.gca()
plt.ylabel('Mass Frac')
plt.xlabel('time, s')

#ax.spines['right'].set_visible(False)
#ax.spines['top'].set_visible(False)

plt.legend()
plt.grid()

plt.show()


plt.figure()
plt.plot(time_reaction,temperature)
ax = plt.gca()
plt.ylabel('T, K')
plt.xlabel('time, s')

#ax.spines['right'].set_visible(False)
#ax.spines['top'].set_visible(False)

plt.grid()

plt.show()


plt.figure()
plt.plot(time_reaction,temperature_v)
ax = plt.gca()
plt.ylabel('Vib. T, K')
plt.xlabel('time, s')

#ax.spines['right'].set_visible(False)
#ax.spines['top'].set_visible(False)

plt.grid()

plt.show()