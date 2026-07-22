
/// [example_code]
// Must include this header file to use the Mutation++ library
#include "mutation++.h"

using namespace Mutation;
using namespace Mutation::Thermodynamics;
using namespace std;

// Prints the header of the output table
void printHeader_vib(const Mixture& mix)
{
    cout << setw(8) << "Time[s]";
    cout << setw(12) << "T[K]";
    cout << setw(12) << "Tv[K]";
    cout << setw(12) << "P[Pa]";
    cout << setw(12) << "rho[kg/m^3]";
    //cout << setw(12) << "e[J/kg]";
    for (int i = 0; i < mix.nSpecies(); ++i)
        cout << setw(12) << "Y_" + mix.speciesName(i);
    std::cout << std::setw(12) << "gamma[1]";
    cout << endl;
}

// Prints the mixture properties at the given time
void printResults_vib(double time, const Mixture& mix)
{
    cout << setw(8) << time;
    cout << setw(12) << mix.T();
    cout << setw(12) << mix.Tv();
    cout << setw(12) << mix.P();
    cout << setw(12) << mix.density();
    //cout << setw(12) << mix.mixtureEnergyMass();
    for (int i = 0; i < mix.nSpecies(); ++i)
        cout << setw(12) << mix.Y()[i];
    cout << setw(12) << mix.mixtureFrozenGamma();
    cout << endl;
}


// Main entry point
int main()
{
    // Initial conditions are defined here
    const double T_init  = 4000.0;  // K
    const double Tv_init = 250.0; // K

    // TODO: Can I fix pressure instead of density? (probably not; dens = conservation of mass)
    const double p = 1.6e3; // Pa

    const double rho_init = 3.76e-3; // kg/m^3

    // First create the mixture object
    MixtureOptions opts("air_5");

    //opts.setStateModel("ChemNonEq1T"); // chemical noneq. w/ 1T
    opts.setStateModel("ChemNonEqTTv");  // chemical noneq. w/ 2T

    opts.setThermodynamicDatabase("RRHO");    // Thermo database is RRHO
    //opts.setViscosityAlgorithm("Gupta-Yos");

    Mixture mix(opts);                        // Init. the mixture with opts

    // Setup arrays
    double rhoi [mix.nSpecies()];
    double wdot [mix.nSpecies()];

    // Set state of mixture to the initial conditions
    rhoi[mix.speciesIndex("NO")] = 0.0;
    rhoi[mix.speciesIndex("N")] = 0.0;
    rhoi[mix.speciesIndex("N2")] = 0.78 * rho_init;

    rhoi[mix.speciesIndex("O")]  = 0.0;
    rhoi[mix.speciesIndex("O2")] = 0.22 * rho_init;

    mix.setState(rhoi, &T_init, 1); // set state using {rho_i, T}

    // Get the mixture energy which is conserved during the simulation
    double energy_tot = mix.mixtureEnergyMass() * mix.density(); // J/m^3

    double T[2] = {T_init, Tv_init};
    mix.setState(rhoi, T, 1); // set state using {rho_i, T, Tv}

    // Get the mixture energy which is conserved during the simulation
    double energies_mix [2];
    mix.mixtureEnergies(energies_mix);

    double energies_tot [2];
    energies_tot[0] = energies_mix[0]*mix.density();
    energies_tot[1] = energies_mix[1]*mix.density();

    double s1; // energy transfer source

    // Write the results header and initial conditions
    printHeader_vib(mix);

    printResults_vib(0.0, mix);

    // Integrate the species mass conservation equations forward in time
    double dt   = 0.0;
    double time = 0.0;
    double tout = 1e-6;

    while (time < 10.0) {
        // Get the species production rates
        mix.netProductionRates(wdot);

        dt = 0.0;
        for (int i = 0; i < mix.nSpecies(); ++i)
            //dt = 1.0e-9 * std::abs(rho_init * mix.Y()[i] / wdot[i]); // Compute "stable" time-step based on maximum allowed change in species densities
            dt = 5e-6;
        dt = min(dt / mix.nSpecies(), tout - time);

        // Integrate in time
        for (int i = 0; i < mix.nSpecies(); ++i)
            rhoi[i] += wdot[i] * dt;

        // Set the new state of the mixture (using conserved variables)
        // One temperature model:
        //mix.setState(rhoi, &energy_tot);

        // Two temperature model:
        mix.setState(rhoi, energies_tot);

        // Required for two-temperature model: Update second energy/temperature
        mix.energyTransferSource(&s1);
        energies_tot[1] += dt * s1;

        time += dt;

        // Print results at specified time intervals
        if (std::abs(tout-time) < 1.0e-10) {
           printResults_vib(time, mix);

           if (tout > 9.9)          tout += 10.0;
           else if (tout > 0.99)    tout += 1.0;
           else if (tout > 0.099)   tout += 0.1;
           else if (tout > 0.0099)  tout += 0.01;
           else if (tout > 0.00099) tout += 0.001;
           else                     tout += 0.0001;
        }
    }

    // Now get the equilibrium values
    mix.equilibriumComposition(mix.T(), mix.P(), rhoi); // puts X_i in rhoi
    mix.convert<X_TO_Y>(rhoi, rhoi);                    // converts X_i to Y_i

    cout << "Equilibrium mass fractions at " << mix.T() << " K and "
         << mix.P() << " Pa:" << endl;

    for (int i = 0; i < mix.nSpecies(); ++i)
        cout << setw(15) << mix.speciesName(i) << ":"
             << setw(15) << rhoi[i] << endl;

    return 0;
}
/// [example_code]

