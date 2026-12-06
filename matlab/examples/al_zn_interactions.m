function database = al_zn_interactions()
%AL_ZN_INTERACTIONS Al-Zn interactions read from an open NIMS TDB.
%   https://raw.githubusercontent.com/pycalphad/pycalphad/develop/pycalphad/tests/databases/alzn_mey.tdb
%   The file says it was created by T. Abe, K. Hashimoto, and Y. Sawada,
%   NIMS, dated 2011.11.9, Copyright (C) NIMS 2009. Its header says the
%   parameters are taken from Sabine an Mey, "Reevaluation of the Al-Zn
%   System," Z. Metallkd. 84 (1993) 451-455. That paper was not opened.
%   The interaction lines themselves have no separate reference tag. The
%   numbers below are the ones printed on those lines, and the temperature
%   limits are the 298.15 K and 6000 K printed on the same lines.
%
%   Liquid (AL,ZN):
%     L(AL,ZN;0) = 10465.5 - 3.39259 T
%   Fcc (AL,ZN), one sublattice in this file:
%     L(AL,ZN;0) = 7297.5 + 0.47512 T
%     L(AL,ZN;1) = 6612.9 - 4.5911 T
%     L(AL,ZN;2) = -3097.2 + 3.30635 T
%   Hcp (AL,ZN):
%     L(AL,ZN;0) = 18821.0 - 8.95255 T
%     L(AL,ZN;3) = -702.8
%   The Zn ELEMENT line names the reference state HCP_ZN. The phase in the
%   same file is HCP_A3, and that is the phase stored here.

    dm = calphad.data_model;
    elements = [
        dm.element_record('AL', 2.6982e+01, 4.5773e+03, 2.8322e+01, 'FCC_A1')
        dm.element_record('ZN', 6.5390e+01, 5.6568e+03, 4.1631e+01, 'HCP_A3')
        ];
    species = [
        dm.species_record('AL', struct('AL', 1))
        dm.species_record('ZN', struct('ZN', 1))
        ];
    phases = [
        dm.phase_record('LIQUID', 1, {'AL', 'ZN'})
        dm.phase_record('FCC_A1', 1, {'AL', 'ZN'})
        dm.phase_record('HCP_A3', 1, {'AL', 'ZN'})
        ];
    parameters = { ...
        Lpar('LIQUID', {'AL', 'ZN'}, 0, [10465.5, -3.39259], 'anMey1993', 298.15, 6000)
        Lpar('FCC_A1', {'AL', 'ZN'}, 0, [7297.5, 0.47512], 'anMey1993', 298.15, 6000)
        Lpar('FCC_A1', {'AL', 'ZN'}, 1, [6612.9, -4.5911], 'anMey1993', 298.15, 6000)
        Lpar('FCC_A1', {'AL', 'ZN'}, 2, [-3097.2, 3.30635], 'anMey1993', 298.15, 6000)
        Lpar('HCP_A3', {'AL', 'ZN'}, 0, [18821.0, -8.95255], 'anMey1993', 298.15, 6000)
        Lpar('HCP_A3', {'AL', 'ZN'}, 3, -702.8, 'anMey1993', 298.15, 6000)
        };
    database = dm.database(elements, species, [], phases, parameters);
end

function parameter = Lpar(phase_name, constituents, degree, coefficients, ref, T_low, T_high)
    parameter = calphad.mixing.L_parameter( ...
        phase_name, constituents, degree, coefficients, ref, T_low, T_high);
end
