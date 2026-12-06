function database = fe_c_interactions()
%FE_C_INTERACTIONS Iron-carbon interaction parameters read from an open TDB.
%   The numbers are the L parameters in the supplementary database of
%   H. Goehring, O. Fabrichnaya, A. Leineweber, and E. J. Mittemeijer,
%   "Thermodynamics of the Fe-N and Fe-N-C Systems: The Fe-N and Fe-N-C
%   Phase Diagrams Revisited," Metallurgical and Materials Transactions A
%   47 (2016) 6173-6186, DOI 10.1007/s11661-016-3731-0:
%   https://media.springernature.com/original/springer-static/esm/art%3A10.1007%2Fs11661-016-3731-0/MediaObjects/11661_2016_3731_MOESM1_ESM.txt
%
%   That file writes the temperature limits as ",," (the database
%   default). The unary functions in the same file run from 298.15 K to
%   6000 K, and these pieces use that interval. The polynomials themselves
%   are the lines below.
%
%   Liquid, bcc, and fcc interactions are tagged 85Gus in the file:
%   P. Gustafson, Scand. J. Metall. 14 (1985) 259-267. The journal article
%   was not available as an open text; the values were read from the
%   supplementary TDB, which cites that paper. The hcp C,VA interactions
%   are tagged NEW, "New parameter from this work," so they are cited to
%   Goehring, Fabrichnaya, Leineweber, and Mittemeijer (2016).
%
%   Constituent order is the order printed in the TDB. For a binary L the
%   Redlich-Kister difference is first constituent minus second.
%
%   Not entered, because this file is the interaction model rather than a
%   full database: GHSER and end-member G expressions, and every TC/BMAGN
%   magnetic parameter.
%
%   Omitted phases and parameters:
%   - Cementite (CEMENTITE_D011) has end-member G(FE:C) and G(FE:VA) in
%     the same file and no L(FE:C,VA) excess interaction.
%   - Graphite and diamond are pure carbon; graphite is stored only so
%     carbon has its stable phase.
%   - Every nitrogen parameter, including liquid Fe,N and the ternary
%     C,Fe,N terms (91Fri, 91Du) and the NEW C,N terms on fcc and hcp.
%     Those belong to Fe-N-C, not to the binary interaction set.
%
%   Liquid, one sublattice (C,Fe), tag 85Gus:
%     L(C,FE;0) = -124320 + 28.5 T
%     L(C,FE;1) =  19300
%     L(C,FE;2) =  49260 - 19 T
%   Bcc, (Fe)1(C,VA)3, tag 85Gus:
%     L(FE:C,VA;0) = -190 T
%   Fcc, (Fe)1(C,VA)1, tag 85Gus:
%     L(FE:C,VA;0) = -34671
%   Hcp, (Fe)1(C,VA)0.5, tag NEW (Goehring et al. 2016):
%     L(FE:C,VA;0) = -53059
%     L(FE:C,VA;1) = -38756

    dm = calphad.data_model;
    elements = [
        dm.element_record('C', 12.011, 1054, 5.7423, 'GRAPHITE')
        dm.element_record('FE', 55.847, 4489, 27.28, 'BCC_A2')
        ];
    species = [
        dm.species_record('C', struct('C', 1))
        dm.species_record('FE', struct('FE', 1))
        dm.species_record('VA')
        ];
    phases = [
        dm.phase_record('GRAPHITE', 1, {'C'})
        dm.phase_record('LIQUID', 1, {'C', 'FE'})
        dm.phase_record('BCC_A2', [1, 3], {{'FE'}, {'C', 'VA'}})
        dm.phase_record('FCC_A1', [1, 1], {{'FE'}, {'C', 'VA'}})
        dm.phase_record('HCP_A3', [1, 0.5], {{'FE'}, {'C', 'VA'}})
        ];
    parameters = { ...
        Lpar('LIQUID', {'C', 'FE'}, 0, [-124320, 28.5], '85Gus')
        Lpar('LIQUID', {'C', 'FE'}, 1, 19300, '85Gus')
        Lpar('LIQUID', {'C', 'FE'}, 2, [49260, -19], '85Gus')
        Lpar('BCC_A2', {{'FE'}, {'C', 'VA'}}, 0, [0, -190], '85Gus')
        Lpar('FCC_A1', {{'FE'}, {'C', 'VA'}}, 0, -34671, '85Gus')
        Lpar('HCP_A3', {{'FE'}, {'C', 'VA'}}, 0, -53059, '16Goehring')
        Lpar('HCP_A3', {{'FE'}, {'C', 'VA'}}, 1, -38756, '16Goehring')
        };
    database = dm.database(elements, species, [], phases, parameters);
end

function parameter = Lpar(phase_name, constituents, degree, coefficients, ref)
    parameter = calphad.mixing.L_parameter( ...
        phase_name, constituents, degree, coefficients, ref, 298.15, 6000);
end
