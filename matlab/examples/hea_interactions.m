function database = hea_interactions()
% HEA_INTERACTIONS Ternary and higher-order interactions from an open HEA TDB.
%   File: https://raw.githubusercontent.com/pycalphad/binder/develop/multicomponent-databases/mpea-02b.tdb
%   Header: "Database for high entropy alloys version 2.0, January 2017.
%   Database created 2016.11.13 by Bengt Hallstedt. Version 2 created
%   2017.01.17. Version 2b created 2017.07.24."
%   Only the Ternary systems and Higher-order systems sections are
%   transcribed. Binary lines earlier in the file are not. A1_FCC and
%   A2_BCC repeat FCC_A1 and BCC_A2; the file calls them the disordered
%   parts, and those copies are not stored again.
%   A section is omitted when its comment says unpublished, speculative,
%   or not yet modelled. A parameter is omitted when its reference-list
%   entry says unpublished or estimated. PAR lines written as G with two
%   or three constituents on one sublattice are stored as L. ZERO in this
%   file is the constant 0 from 298.15 K to 6000 K.
%   Omitted sections:
%     Al-Co-Fe
%     Al-Co-Mn
%     Al-Cr-Fe
%     Al-Mn-Ni
%     Co-Cr-Fe
%     Co-Cr-Mn
%     Co-Mn-C
%     Co-Mn-Ni
%     Cr-Mn-Ni
%     Mn-Ni-C
%   Read but not stored:
%     L(M23C6_S,CR,FE:C;0) = 7600 and L(M23C6_S,CR,FE:C;1) = -50140,
%     tag 14Khv. The file defines M23C6_D84 and does not define M23C6_S.
%     L(AL5FE2,AL:FE,MN;0), L(AL2FE,AL:FE,MN;0), and L(AL12MN,AL:FE,MN;0)
%     are +ZERO, tag 13Lin. MN is not a constituent of AL5FE2 or AL2FE,
%     and FE is not a constituent of AL12MN.
%     Eight carbide lines are numeric multiples of L0COCR23 and L1COCR23
%     rather than a polynomial, so they were not reduced.
%   L(FCC_A1,AL,MN:C,VA;0) = -50000, tag 10Chi, is stored. Both sublattices
%   mix, so calphad.mixing.excess_G rejects FCC_A1. M23C6_D84 also has a
%   reciprocal parameter and is rejected the same way.
%   The Co-Cr-C section prints two different L(BCC_A2,CO,CR:C;0) lines,
%   both tagged 97Kus: 17208-13.519*T and -5470. Neither is stored.
%   Tags that are stored:
%     01Dup  not expanded in the reference list of the file
%     04Oht  not expanded in the reference list of the file
%     06Hal3  not expanded in the reference list of the file
%     08Con  not expanded in the reference list of the file
%     09Zha2  not expanded in the reference list of the file
%     10Chi  not expanded in the reference list of the file
%     11Dju  not expanded in the reference list of the file
%     13Lin  not expanded in the reference list of the file
%     14Kap  not expanded in the reference list of the file
%     14Khv  not expanded in the reference list of the file
%     14Wan  not expanded in the reference list of the file
%     15Liu  not expanded in the reference list of the file
%     16Hal6  not expanded in the reference list of the file
%     16Hal8  not expanded in the reference list of the file
%     16Liu  not expanded in the reference list of the file
%     17Hal3  not expanded in the reference list of the file
%     87Gab  not expanded in the reference list of the file
%     88Fer1  not expanded in the reference list of the file
%     88Fer2  not expanded in the reference list of the file
%     91Lee  not expanded in the reference list of the file
%     93Lee1  not expanded in the reference list of the file
%     93Lee2  not expanded in the reference list of the file
%     93Lee3  not expanded in the reference list of the file
%     93Qiu  not expanded in the reference list of the file
%     97Kus  not expanded in the reference list of the file
%     Null  not expanded in the reference list of the file
%
%   L lines print blank limits (,,). Functions in the same file, including ZERO, run from 298.15 K to 6000 K, and that interval is stored.

    dm = calphad.data_model;
    elements = [
        dm.element_record('AL', 26.98154, 4540., 28.30, 'FCC_A1')
        dm.element_record('C', 12.011, 1054.0, 5.7423, 'GRAPHITE_A9')
        dm.element_record('CO', 58.9332, 4765.567, 30.0400, 'HCP_A3')
        dm.element_record('CR', 51.996, 4050.0, 23.5429, 'BCC_A2')
        dm.element_record('FE', 55.847, 4489.0, 27.2797, 'BCC_A2')
        dm.element_record('MN', 54.9380, 4995.696, 32.2206, 'CBCC_A12')
        dm.element_record('NI', 58.69, 4787.0, 29.7955, 'FCC_A1')
        ];
    species = [
        dm.species_record('AL', struct('AL', 1))
        dm.species_record('C', struct('C', 1))
        dm.species_record('CO', struct('CO', 1))
        dm.species_record('CR', struct('CR', 1))
        dm.species_record('FE', struct('FE', 1))
        dm.species_record('MN', struct('MN', 1))
        dm.species_record('NI', struct('NI', 1))
        dm.species_record('VA')
        ];
    phases = [
        dm.phase_record('LIQUID', 1, {'AL', 'C', 'CO', 'CR', 'FE', 'MN', 'NI'})
        dm.phase_record('FCC_A1', [1, 1], {{'AL', 'CO', 'CR', 'FE', 'MN', 'NI'}, {'C', 'VA'}})
        dm.phase_record('BCC_A2', [1, 3], {{'AL', 'CO', 'CR', 'FE', 'MN', 'NI'}, {'C', 'VA'}})
        dm.phase_record('B2_BCC', [0.5, 0.5, 3], {{'AL', 'CO', 'CR', 'FE', 'MN', 'NI', 'VA'}, {'AL', 'CO', 'CR', 'FE', 'MN', 'NI', 'VA'}, {'C', 'VA'}})
        dm.phase_record('HCP_A3', [1, 0.5], {{'AL', 'CO', 'CR', 'FE', 'MN', 'NI'}, {'C', 'VA'}})
        dm.phase_record('SIGMA_D8B', [10, 4, 16], {{'AL', 'CO', 'FE', 'MN', 'NI'}, {'CR'}, {'AL', 'CO', 'CR', 'FE', 'MN', 'NI'}})
        dm.phase_record('KAPPA_E21', [1, 3, 1], {{'AL'}, {'CO', 'FE', 'MN', 'NI'}, {'C', 'VA'}})
        dm.phase_record('CBCC_A12', [1, 1], {{'AL', 'CO', 'CR', 'FE', 'MN', 'NI'}, {'C', 'VA'}})
        dm.phase_record('CUB_A13', [1, 1], {{'AL', 'CO', 'CR', 'FE', 'MN', 'NI'}, {'C', 'VA'}})
        dm.phase_record('AL13FE4', [0.6275, 0.235, 0.1375], {{'AL'}, {'FE', 'MN', 'NI'}, {'AL', 'VA'}})
        dm.phase_record('AL6MN_D2H', [6, 1], {{'AL'}, {'FE', 'MN'}})
        dm.phase_record('AL4MN_MU', [4, 1], {{'AL'}, {'FE', 'MN'}})
        dm.phase_record('AL8MN5_D810', [12, 5, 9], {{'AL'}, {'MN'}, {'AL', 'FE', 'MN'}})
        dm.phase_record('AL5CO2_D811', [5, 2], {{'AL'}, {'CO', 'FE', 'NI'}})
        dm.phase_record('AL5FE2', [5, 2], {{'AL'}, {'FE', 'NI'}})
        dm.phase_record('AL3NI2_D513', [3, 2, 1], {{'AL'}, {'AL', 'FE', 'NI'}, {'NI', 'VA'}})
        dm.phase_record('M7C3_D101', [7, 3], {{'CO', 'CR', 'FE', 'MN', 'NI'}, {'C'}})
        dm.phase_record('CEMENTITE_D011', [3, 1], {{'CO', 'CR', 'FE', 'MN', 'NI'}, {'C'}})
        dm.phase_record('HIGH_SIGMA', [10, 4, 16], {{'AL', 'CO', 'FE', 'MN', 'NI'}, {'CR'}, {'AL', 'CO', 'FE', 'CR', 'MN', 'NI'}})
        dm.phase_record('M23C6_D84', [20, 3, 6], {{'CO', 'CR', 'FE', 'MN', 'NI'}, {'CO', 'CR', 'FE', 'MN', 'NI'}, {'C'}})
        dm.phase_record('M5C2', [5, 2], {{'FE', 'MN'}, {'C'}})
        dm.phase_record('GRAPHITE_A9', 1, {'C'})
        ];
    parameters = { ...
        % Al-Co-C
        Lpar('LIQUID', {'AL', 'C', 'CO'}, 0, 0, '04Oht', 298.15, 6000)
        Lpar('LIQUID', {'AL', 'C', 'CO'}, 1, 0, '04Oht', 298.15, 6000)
        Lpar('LIQUID', {'AL', 'C', 'CO'}, 2, -260000, '04Oht', 298.15, 6000)
        % Al-Co-Cr
        Lpar('LIQUID', {'AL', 'CO', 'CR'}, 0, 30000, '15Liu', 298.15, 6000)
        Lpar('FCC_A1', {{'AL', 'CO', 'CR'}, {'VA'}}, 0, [990, 8.278], '16Liu', 298.15, 6000)
        Lpar('BCC_A2', {{'AL', 'CO', 'CR'}, {'VA'}}, 0, -28128, '16Liu', 298.15, 6000)
        Lpar('BCC_A2', {{'AL', 'CO', 'CR'}, {'VA'}}, 1, [123468, -61.879], '16Liu', 298.15, 6000)
        Lpar('BCC_A2', {{'AL', 'CO', 'CR'}, {'VA'}}, 2, [-12107, -32.267], '16Liu', 298.15, 6000)
        Lpar('B2_BCC', {{'AL', 'CO'}, {'CR'}, {'VA'}}, 0, -30895, '16Liu', 298.15, 6000)
        Lpar('B2_BCC', {{'CR'}, {'AL', 'CO'}, {'VA'}}, 0, -30895, '16Liu', 298.15, 6000)
        Lpar('B2_BCC', {{'CO', 'CR'}, {'AL'}, {'VA'}}, 0, -11069, '16Liu', 298.15, 6000)
        Lpar('B2_BCC', {{'AL'}, {'CO', 'CR'}, {'VA'}}, 0, -11069, '16Liu', 298.15, 6000)
        Lpar('HCP_A3', {{'AL', 'CO', 'CR'}, {'VA'}}, 0, 25000, '15Liu', 298.15, 6000)
        Lpar('SIGMA_D8B', {{'CO'}, {'CR'}, {'AL', 'CR'}}, 0, -200000, '16Liu', 298.15, 6000)
        % Al-Co-Ni
        Lpar('LIQUID', {'AL', 'CO', 'NI'}, 0, 20000, '16Liu', 298.15, 6000)
        Lpar('FCC_A1', {{'AL', 'CO', 'NI'}, {'VA'}}, 0, 0, '16Liu', 298.15, 6000)
        Lpar('BCC_A2', {{'AL', 'CO', 'NI'}, {'VA'}}, 0, -15483, '16Liu', 298.15, 6000)
        Lpar('B2_BCC', {{'AL', 'CO'}, {'NI'}, {'VA'}}, 0, -21769, '16Liu', 298.15, 6000)
        Lpar('B2_BCC', {{'NI'}, {'AL', 'CO'}, {'VA'}}, 0, -21769, '16Liu', 298.15, 6000)
        % Al-Cr-Ni
        Lpar('LIQUID', {'AL', 'CR', 'NI'}, 0, 16000, '01Dup', 298.15, 6000)
        Lpar('FCC_A1', {{'AL', 'CR', 'NI'}, {'VA'}}, 0, 30300, '01Dup', 298.15, 6000)
        Lpar('BCC_A2', {{'AL', 'CR', 'NI'}, {'VA'}}, 0, 42500, '01Dup', 298.15, 6000)
        % Al-Fe-C
        Lpar('LIQUID', {'AL', 'C', 'FE'}, 0, -49000, '08Con', 298.15, 6000)
        Lpar('FCC_A1', {{'AL', 'FE'}, {'C'}}, 0, [-104000, 80], '08Con', 298.15, 6000)
        Lpar('FCC_A1', {{'AL', 'FE'}, {'C'}}, 1, 81000, '08Con', 298.15, 6000)
        Lpar('KAPPA_E21', {{'AL'}, {'FE'}, {'C', 'VA'}}, 0, [13752, -24], '10Chi', 298.15, 6000)
        % Al-Fe-Mn
        Lpar('LIQUID', {'AL', 'FE', 'MN'}, 0, 0, '13Lin', 298.15, 6000)
        Lpar('FCC_A1', {{'AL', 'FE', 'MN'}, {'VA'}}, 0, -42500, '13Lin', 298.15, 6000)
        Lpar('FCC_A1', {{'AL', 'FE', 'MN'}, {'VA'}}, 1, 0, '13Lin', 298.15, 6000)
        Lpar('FCC_A1', {{'AL', 'FE', 'MN'}, {'VA'}}, 2, -31800, '13Lin', 298.15, 6000)
        Lpar('BCC_A2', {{'AL', 'FE', 'MN'}, {'VA'}}, 0, 0, '13Lin', 298.15, 6000)
        Lpar('HCP_A3', {{'AL', 'FE', 'MN'}, {'VA'}}, 0, 0, '13Lin', 298.15, 6000)
        Lpar('CBCC_A12', {{'AL', 'FE', 'MN'}, {'VA'}}, 0, 0, '13Lin', 298.15, 6000)
        Lpar('CUB_A13', {{'AL', 'FE', 'MN'}, {'VA'}}, 0, -45000, '13Lin', 298.15, 6000)
        Lpar('CUB_A13', {{'AL', 'FE', 'MN'}, {'VA'}}, 1, 24000, '13Lin', 298.15, 6000)
        Lpar('CUB_A13', {{'AL', 'FE', 'MN'}, {'VA'}}, 2, 0, '13Lin', 298.15, 6000)
        Lpar('AL13FE4', {{'AL'}, {'FE', 'MN'}, {'AL'}}, 0, -624, '13Lin', 298.15, 6000)
        Lpar('AL13FE4', {{'AL'}, {'FE', 'MN'}, {'VA'}}, 0, 0, '13Lin', 298.15, 6000)
        Lpar('AL6MN_D2H', {{'AL'}, {'FE', 'MN'}}, 0, -18270, '13Lin', 298.15, 6000)
        Lpar('AL4MN_MU', {{'AL'}, {'FE', 'MN'}}, 0, -27200, '13Lin', 298.15, 6000)
        Lpar('AL8MN5_D810', {{'AL'}, {'MN'}, {'AL', 'FE'}}, 0, -202800, '13Lin', 298.15, 6000)
        Lpar('AL8MN5_D810', {{'AL'}, {'MN'}, {'FE', 'MN'}}, 0, -525200, '13Lin', 298.15, 6000)
        % Al-Fe-Ni
        Lpar('LIQUID', {'AL', 'FE', 'NI'}, 0, [-62066.21, 11.7632], '09Zha2', 298.15, 6000)
        Lpar('LIQUID', {'AL', 'FE', 'NI'}, 1, 57195, '09Zha2', 298.15, 6000)
        Lpar('LIQUID', {'AL', 'FE', 'NI'}, 2, -8440.93, '09Zha2', 298.15, 6000)
        Lpar('FCC_A1', {{'AL', 'FE', 'NI'}, {'VA'}}, 0, 0, '09Zha2', 298.15, 6000)
        Lpar('FCC_A1', {{'AL', 'FE', 'NI'}, {'VA'}}, 1, [-178140.69, 96.0612], '09Zha2', 298.15, 6000)
        Lpar('FCC_A1', {{'AL', 'FE', 'NI'}, {'VA'}}, 2, [-207403.88, 117.74], '09Zha2', 298.15, 6000)
        Lpar('BCC_A2', {{'AL', 'FE', 'NI'}, {'VA'}}, 0, -85763.63, '09Zha2', 298.15, 6000)
        Lpar('BCC_A2', {{'AL', 'FE', 'NI'}, {'VA'}}, 1, -23327.05, '09Zha2', 298.15, 6000)
        Lpar('BCC_A2', {{'AL', 'FE', 'NI'}, {'VA'}}, 2, -63420.34, '09Zha2', 298.15, 6000)
        Lpar('B2_BCC', {{'AL', 'FE'}, {'NI'}, {'VA'}}, 0, -29728.16, '09Zha2', 298.15, 6000)
        Lpar('B2_BCC', {{'NI'}, {'AL', 'FE'}, {'VA'}}, 0, -29728.16, '09Zha2', 298.15, 6000)
        Lpar('B2_BCC', {{'AL', 'NI'}, {'FE'}, {'VA'}}, 0, -57636.58, '09Zha2', 298.15, 6000)
        Lpar('B2_BCC', {{'FE'}, {'AL', 'NI'}, {'VA'}}, 0, -57636.58, '09Zha2', 298.15, 6000)
        Lpar('B2_BCC', {{'FE', 'NI'}, {'AL'}, {'VA'}}, 0, -26029.79, '09Zha2', 298.15, 6000)
        Lpar('B2_BCC', {{'AL'}, {'FE', 'NI'}, {'VA'}}, 0, -26029.79, '09Zha2', 298.15, 6000)
        Lpar('AL5CO2_D811', {{'AL'}, {'FE', 'NI'}}, 0, -19092.108, '09Zha2', 298.15, 6000)
        Lpar('AL5FE2', {{'AL'}, {'FE', 'NI'}}, 0, -239686.86, '09Zha2', 298.15, 6000)
        Lpar('AL3NI2_D513', {{'AL'}, {'FE', 'NI'}, {'NI'}}, 0, [888.5628, -55], '09Zha2', 298.15, 6000)
        Lpar('AL3NI2_D513', {{'AL'}, {'FE', 'NI'}, {'VA'}}, 0, [888.5628, -55], '09Zha2', 298.15, 6000)
        % Al-Mn-C
        Lpar('FCC_A1', {{'AL', 'MN'}, {'C', 'VA'}}, 0, -50000, '10Chi', 298.15, 6000)
        % Al-Ni-C
        Lpar('LIQUID', {'AL', 'C', 'NI'}, 0, 100000, '14Wan', 298.15, 6000)
        Lpar('LIQUID', {'AL', 'C', 'NI'}, 1, 0, '14Wan', 298.15, 6000)
        Lpar('LIQUID', {'AL', 'C', 'NI'}, 2, -50000, '14Wan', 298.15, 6000)
        % Co-Cr-C
        Lpar('LIQUID', {'C', 'CO', 'CR'}, 0, -258600, '14Kap', 298.15, 6000)
        Lpar('LIQUID', {'C', 'CO', 'CR'}, 1, 8060, '14Kap', 298.15, 6000)
        Lpar('LIQUID', {'C', 'CO', 'CR'}, 2, 33500, '14Kap', 298.15, 6000)
        Lpar('FCC_A1', {{'CO', 'CR'}, {'C'}}, 0, 0, '14Kap', 298.15, 6000)
        Lpar('HCP_A3', {{'CO', 'CR'}, {'C'}}, 0, -6436, '97Kus', 298.15, 6000)
        Lpar('M7C3_D101', {{'CO', 'CR'}, {'C'}}, 0, [339880, -192], '14Kap', 298.15, 6000)
        Lpar('M7C3_D101', {{'CO', 'CR'}, {'C'}}, 1, [230500, -117], '14Kap', 298.15, 6000)
        Lpar('CEMENTITE_D011', {{'CO', 'CR'}, {'C'}}, 0, [160000, -80], '17Hal3', 298.15, 6000)
        % Co-Cr-Ni
        Lpar('LIQUID', {'CO', 'CR', 'NI'}, 0, -16000, '16Liu', 298.15, 6000)
        Lpar('FCC_A1', {{'CO', 'CR', 'NI'}, {'VA'}}, 0, [-40710, 13.533], '16Liu', 298.15, 6000)
        Lpar('BCC_A2', {{'CO', 'CR', 'NI'}, {'VA'}}, 0, [-60134, 17.7], '16Liu', 298.15, 6000)
        Lpar('HCP_A3', {{'CO', 'CR', 'NI'}, {'VA'}}, 0, -10000, '16Hal8', 298.15, 6000)
        Lpar('SIGMA_D8B', {{'CO', 'NI'}, {'CR'}, {'CR'}}, 0, [-140000, 100], '16Hal8', 298.15, 6000)
        Lpar('HIGH_SIGMA', {{'CO', 'NI'}, {'CR'}, {'CR'}}, 0, [-140000, 100], '16Hal8', 298.15, 6000)
        % Co-Fe-C
        Lpar('LIQUID', {'C', 'CO', 'FE'}, 0, [11646, -5.657], '88Fer1', 298.15, 6000)
        Lpar('FCC_A1', {{'CO', 'FE'}, {'C'}}, 0, 313, '88Fer1', 298.15, 6000)
        Lpar('FCC_A1', {{'CO', 'FE'}, {'C'}}, 1, -1063, '88Fer1', 298.15, 6000)
        % Co-Ni-C
        Lpar('LIQUID', {'C', 'CO', 'NI'}, 0, [50462, -27.562], '88Fer2', 298.15, 6000)
        Lpar('FCC_A1', {{'CO', 'NI'}, {'C'}}, 0, 18289, '88Fer2', 298.15, 6000)
        Lpar('FCC_A1', {{'CO', 'NI'}, {'C'}}, 1, -9924, '88Fer2', 298.15, 6000)
        Lpar('HCP_A3', {{'CO', 'NI'}, {'C'}}, 0, 6000, '88Fer2', 298.15, 6000)
        Lpar('BCC_A2', {{'CO', 'NI'}, {'C'}}, 0, 6000, '88Fer2', 298.15, 6000)
        % Cr-Fe-C
        Lpar('LIQUID', {'C', 'CR', 'FE'}, 0, -528500, '14Khv', 298.15, 6000)
        Lpar('LIQUID', {'C', 'CR', 'FE'}, 1, 57150, '14Khv', 298.15, 6000)
        Lpar('LIQUID', {'C', 'CR', 'FE'}, 2, 62630, '14Khv', 298.15, 6000)
        Lpar('BCC_A2', {{'CR', 'FE'}, {'C'}}, 0, [-1320000, 667.7], '14Khv', 298.15, 6000)
        Lpar('FCC_A1', {{'CR', 'FE'}, {'C'}}, 0, [-69534, 3.2353], '14Khv', 298.15, 6000)
        Lpar('CEMENTITE_D011', {{'CR', 'FE'}, {'C'}}, 0, [14586, -9.18], '14Khv', 298.15, 6000)
        Lpar('M23C6_D84', {{'CR', 'FE'}, {'CR'}, {'C'}}, 0, 6609, '14Khv', 298.15, 6000)
        Lpar('M23C6_D84', {{'CR', 'FE'}, {'FE'}, {'C'}}, 0, 6609, '14Khv', 298.15, 6000)
        Lpar('M23C6_D84', {{'CR'}, {'CR', 'FE'}, {'C'}}, 0, 991, '14Khv', 298.15, 6000)
        Lpar('M23C6_D84', {{'FE'}, {'CR', 'FE'}, {'C'}}, 0, 991, '14Khv', 298.15, 6000)
        Lpar('M23C6_D84', {{'CR', 'FE'}, {'CR'}, {'C'}}, 1, -43600, '14Khv', 298.15, 6000)
        Lpar('M23C6_D84', {{'CR', 'FE'}, {'FE'}, {'C'}}, 1, -43600, '14Khv', 298.15, 6000)
        Lpar('M23C6_D84', {{'CR'}, {'CR', 'FE'}, {'C'}}, 1, -6540, '14Khv', 298.15, 6000)
        Lpar('M23C6_D84', {{'FE'}, {'CR', 'FE'}, {'C'}}, 1, -6540, '14Khv', 298.15, 6000)
        Lpar('M7C3_D101', {{'CR', 'FE'}, {'C'}}, 0, [81940, -61.86], '14Khv', 298.15, 6000)
        Lpar('M7C3_D101', {{'CR', 'FE'}, {'C'}}, 1, -7310, '14Khv', 298.15, 6000)
        Lpar('M7C3_D101', {{'CR', 'FE'}, {'C'}}, 2, 27050, '14Khv', 298.15, 6000)
        % Cr-Fe-Mn
        Lpar('LIQUID', {'CR', 'FE', 'MN'}, 0, 2378, '93Lee3', 298.15, 6000)
        Lpar('FCC_A1', {{'CR', 'FE', 'MN'}, {'VA'}}, 0, [6715, -10.3933], '93Lee3', 298.15, 6000)
        Lpar('BCC_A2', {{'CR', 'FE', 'MN'}, {'VA'}}, 0, -5996, '93Lee3', 298.15, 6000)
        Lpar('SIGMA_D8B', {{'FE'}, {'CR'}, {'CR', 'MN'}}, 0, [-947617, 762.6], '16Hal6', 298.15, 6000)
        Lpar('HCP_A3', {{'CR', 'FE', 'MN'}, {'VA'}}, 0, 34600, '93Qiu', 298.15, 6000)
        % Cr-Fe-Ni
        Lpar('LIQUID', {'CR', 'FE', 'NI'}, 0, 36583, '93Lee1', 298.15, 6000)
        Lpar('LIQUID', {'CR', 'FE', 'NI'}, 1, 13254, '93Lee1', 298.15, 6000)
        Lpar('LIQUID', {'CR', 'FE', 'NI'}, 2, -10018, '93Lee1', 298.15, 6000)
        Lpar('FCC_A1', {{'CR', 'FE', 'NI'}, {'VA'}}, 0, [16580, -9.7835], '93Lee1', 298.15, 6000)
        Lpar('BCC_A2', {{'CR', 'FE', 'NI'}, {'VA'}}, 0, [-2673, 2.04145], '93Lee1', 298.15, 6000)
        % Cr-Mn-C
        Lpar('BCC_A2', {{'CR', 'MN'}, {'C'}}, 0, [-20328, 18.7339], '93Lee2', 298.15, 6000)
        Lpar('BCC_A2', {{'CR', 'MN'}, {'C'}}, 1, [-9162, 4.4183], '93Lee2', 298.15, 6000)
        Lpar('FCC_A1', {{'CR', 'MN'}, {'C'}}, 0, [-19088, 17.5423], '93Lee2', 298.15, 6000)
        Lpar('HCP_A3', {{'CR', 'MN'}, {'C'}}, 0, 60000, '93Lee2', 298.15, 6000)
        Lpar('CBCC_A12', {{'CR', 'MN'}, {'C'}}, 0, [-38349, 22.6925], '93Lee2', 298.15, 6000)
        Lpar('CUB_A13', {{'CR', 'MN'}, {'C'}}, 0, [-31260, 16.4919], '93Lee2', 298.15, 6000)
        Lpar('M23C6_D84', {{'CR', 'MN'}, {'CR'}, {'C'}}, 0, [-173680, 160], '93Lee2', 298.15, 6000)
        Lpar('M23C6_D84', {{'CR', 'MN'}, {'CR'}, {'C'}}, 1, -286614, '93Lee2', 298.15, 6000)
        Lpar('M23C6_D84', {{'CR', 'MN'}, {'MN'}, {'C'}}, 0, [-173680, 160], '93Lee2', 298.15, 6000)
        Lpar('M23C6_D84', {{'CR', 'MN'}, {'MN'}, {'C'}}, 1, -286614, '93Lee2', 298.15, 6000)
        % Cr-Ni-C
        Lpar('FCC_A1', {{'CR', 'NI'}, {'C'}}, 0, 0, '06Hal3', 298.15, 6000)
        Lpar('M23C6_D84', {{'CR', 'NI'}, {'CR'}, {'C'}}, 0, 0, '06Hal3', 298.15, 6000)
        Lpar('M23C6_D84', {{'CR', 'NI'}, {'NI'}, {'C'}}, 0, 0, '06Hal3', 298.15, 6000)
        Lpar('M7C3_D101', {{'CR', 'NI'}, {'C'}}, 0, 0, '06Hal3', 298.15, 6000)
        Lpar('CEMENTITE_D011', {{'CR', 'NI'}, {'C'}}, 0, 27898, 'Null', 298.15, 6000)
        % Fe-Mn-C
        Lpar('LIQUID', {'C', 'FE', 'MN'}, 0, [-71514, -11.3063], '11Dju', 298.15, 6000)
        Lpar('LIQUID', {'C', 'FE', 'MN'}, 1, 19817, '11Dju', 298.15, 6000)
        Lpar('LIQUID', {'C', 'FE', 'MN'}, 2, 27885, '11Dju', 298.15, 6000)
        Lpar('FCC_A1', {{'FE', 'MN'}, {'C'}}, 0, [20082, -11.6312], '11Dju', 298.15, 6000)
        Lpar('HCP_A3', {{'FE', 'MN'}, {'C'}}, 0, [21742, -50.2703], '11Dju', 298.15, 6000)
        Lpar('HCP_A3', {{'FE', 'MN'}, {'C'}}, 1, -32608, '11Dju', 298.15, 6000)
        Lpar('CBCC_A12', {{'FE', 'MN'}, {'C'}}, 0, -36732, '11Dju', 298.15, 6000)
        Lpar('CUB_A13', {{'FE', 'MN'}, {'C'}}, 0, -36732, '11Dju', 298.15, 6000)
        Lpar('CEMENTITE_D011', {{'FE', 'MN'}, {'C'}}, 0, [-7715, 1.3687], '11Dju', 298.15, 6000)
        Lpar('M5C2', {{'FE', 'MN'}, {'C'}}, 0, [8743, -15.1917], '11Dju', 298.15, 6000)
        Lpar('M7C3_D101', {{'FE', 'MN'}, {'C'}}, 0, [20157, -24.7104], '11Dju', 298.15, 6000)
        Lpar('M23C6_D84', {{'FE', 'MN'}, {'FE', 'MN'}, {'C'}}, 0, -95000, '11Dju', 298.15, 6000)
        % Fe-Ni-C
        Lpar('LIQUID', {'C', 'FE', 'NI'}, 0, [122200, -58.8], '87Gab', 298.15, 6000)
        Lpar('LIQUID', {'C', 'FE', 'NI'}, 1, [92200, -58.8], '87Gab', 298.15, 6000)
        Lpar('LIQUID', {'C', 'FE', 'NI'}, 2, [152200, -58.8], '87Gab', 298.15, 6000)
        Lpar('FCC_A1', {{'FE', 'NI'}, {'C'}}, 0, [49074, -7.32], '87Gab', 298.15, 6000)
        Lpar('FCC_A1', {{'FE', 'NI'}, {'C'}}, 1, -25800, '87Gab', 298.15, 6000)
        Lpar('BCC_A2', {{'FE', 'NI'}, {'C'}}, 0, [-956.63, -1.28726], '87Gab', 298.15, 6000)
        Lpar('BCC_A2', {{'FE', 'NI'}, {'C'}}, 1, [1789.03, -1.92912], '87Gab', 298.15, 6000)
        Lpar('CEMENTITE_D011', {{'FE', 'NI'}, {'C'}}, 0, 29400, '87Gab', 298.15, 6000)
        Lpar('M23C6_D84', {{'FE', 'NI'}, {'FE'}, {'C'}}, 0, 196000, '91Lee', 298.15, 6000)
        Lpar('M23C6_D84', {{'FE', 'NI'}, {'NI'}, {'C'}}, 0, 196000, '91Lee', 298.15, 6000)
        Lpar('M7C3_D101', {{'FE', 'NI'}, {'C'}}, 0, 68600, '91Lee', 298.15, 6000)
        % Al-Fe-Mn-C
        Lpar('FCC_A1', {{'AL', 'FE', 'MN'}, {'C'}}, 0, [-679200, 400], '10Chi', 298.15, 6000)
        % Co-Fe-Ni-C
        Lpar('FCC_A1', {{'CO', 'FE', 'NI'}, {'C'}}, 0, -61862, '88Fer2', 298.15, 6000)
        };
    database = dm.database(elements, species, [], phases, parameters);
end

function parameter = Lpar(phase_name, constituents, degree, coefficients, ref, T_low, T_high)
    parameter = calphad.mixing.L_parameter( ...
        phase_name, constituents, degree, coefficients, ref, T_low, T_high);
end
