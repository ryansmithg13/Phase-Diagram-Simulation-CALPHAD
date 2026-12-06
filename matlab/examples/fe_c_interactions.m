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
%   Cementite has no excess L in any description that was actually read.
%   The same supplementary file writes two end-members and no
%   L(CEMENTITE,FE:C,VA). Those end-members are entered as G, not as an
%   invented interaction:
%     G(FE:C) = -8983 + 658.38 T - 113.578 T ln T - 0.003059 T^2 + 610500/T
%               tag 16Goe (Goehring, Fabrichnaya, Leineweber, Mittemeijer,
%               CALPHAD 52 (2016) 38-46; the paper itself was not opened)
%     G(FE:VA) = 3*GHSERFE + 44782 - 11.59 T    tag 16Goe
%   GHSERFE is the function printed in that file:
%     298.15-1811: 1225.7 + 124.134 T - 23.5143 T ln T - 0.00439752 T^2
%                  - 5.8927e-8 T^3 + 77359/T
%     1811-6000:  -25383.581 + 299.31255 T - 46 T ln T + 2.29603e31 T^(-9)
%   P. Gustafson, Scand. J. Metall. 14 (1985) 259-267, was not available
%   as open text. The open thesis of S. Bechter (Montanuniversitaet Leoben,
%   2022, https://pure.unileoben.ac.at/ws/portalfiles/portal/18601377/AC16854681.pdf)
%   reproduces Gustafson's cementite as the stoichiometric compound (Fe)3(C)
%   with no C,VA interaction. B. Hallstedt et al., CALPHAD 34 (2010) 129-133,
%   DOI 10.1016/j.calphad.2010.01.004, was not opened. The pycalphad cementite
%   example quotes a stoichiometric Hallstedt description (no L):
%   https://pycalphad.org/docs/latest/examples/2_Computing_Properties/3_CementiteAnalysis.html
%   That quoted description is not entered, so it does not sit beside the
%   Goehring end-members as a second model.
%
%   BCC magnetic parameters in the same supplementary file, structure factor
%   p = 0.4 and antiferromagnetic factor -1 (TYPE_DEFINITION MAGNETIC -1.0 0.4):
%     TC(FE:VA) = 1043, BMAGN(FE:VA) = 2.22     tag 79Agr
%       J. Agren, Metall. Trans. A 10A (1979) 1847-1852
%     TC(FE:C) = 1043, BMAGN(FE:C) = 2.22       tag 85Gus
%   Cementite magnetic parameters in that file, evaluated by
%   calphad.magnetic.cementite_gibbs with p = 0.28 and antiferromagnetic
%   factor -3 (TYPE_DEFINITION MAGNETIC -3.0 0.28), not by the BCC function:
%     TC(FE:C) = 485          tag 10Hal (Hallstedt et al. 2010, as cited
%                             by the supplementary file; that paper was not opened)
%     BMAGN(FE:C) = 1.51      tag 16Goe
%     TC(FE:VA) = 485         tag 16Goe
%     BMAGN(FE:VA) = 1.51     tag 16Goe
%   The pycalphad quote of a Hallstedt description uses BMAGN = 1.008.
%   That number is not in the supplementary file, and the Hallstedt paper
%   was not opened, so 1.008 is not stored.
%
%   Omitted phases and parameters:
%   - Graphite and diamond are pure carbon; graphite is stored only so
%     carbon has its stable phase.
%   - Every nitrogen parameter, including liquid Fe,N and the ternary
%     C,Fe,N terms (91Fri, 91Du) and the NEW C,N terms on fcc and hcp.
%     Those belong to Fe-N-C, not to the binary interaction set.
%   - Fcc and hcp magnetic parameters (p = 0.28 in the same file).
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
        dm.phase_record('CEMENTITE_D011', [3, 1], {{'FE'}, {'C', 'VA'}})
        ];
    ghser_fe = dm.function_record('GHSERFE', { ...
        dm.piece(298.15, 1811, [1225.7, 124.134, -23.5143, -0.00439752, -5.8927e-8, 77359, 0, 0])
        dm.piece(1811, 6000, [-25383.581, 299.31255, -46, 0, 0, 0, 0, 2.29603e31])
        });
    cementite_fe_va = dm.expr_add(dm.expr_mul(dm.expr_number(3), dm.expr_function('GHSERFE')), ...
        dm.expr_add(dm.expr_number(44782), dm.expr_mul(dm.expr_number(-11.59), dm.expr_T())));
    parameters = { ...
        Lpar('LIQUID', {'C', 'FE'}, 0, [-124320, 28.5], '85Gus')
        Lpar('LIQUID', {'C', 'FE'}, 1, 19300, '85Gus')
        Lpar('LIQUID', {'C', 'FE'}, 2, [49260, -19], '85Gus')
        Lpar('BCC_A2', {{'FE'}, {'C', 'VA'}}, 0, [0, -190], '85Gus')
        Lpar('FCC_A1', {{'FE'}, {'C', 'VA'}}, 0, -34671, '85Gus')
        Lpar('HCP_A3', {{'FE'}, {'C', 'VA'}}, 0, -53059, '16Goehring')
        Lpar('HCP_A3', {{'FE'}, {'C', 'VA'}}, 1, -38756, '16Goehring')
        dm.parameter_record('G', 'CEMENTITE_D011', {{'FE'}, {'C'}}, 0, ...
            dm.piece(298.15, 6000, [-8983, 658.38, -113.578, -0.003059, 0, 610500, 0, 0]), '16Goe')
        dm.parameter_record('G', 'CEMENTITE_D011', {{'FE'}, {'VA'}}, 0, ...
            dm.piece(298.15, 6000, cementite_fe_va), '16Goe')
        mag_par('TC', 'BCC_A2', {{'FE'}, {'VA'}}, 1043, '79Agr')
        mag_par('BMAGN', 'BCC_A2', {{'FE'}, {'VA'}}, 2.22, '79Agr')
        mag_par('TC', 'BCC_A2', {{'FE'}, {'C'}}, 1043, '85Gus')
        mag_par('BMAGN', 'BCC_A2', {{'FE'}, {'C'}}, 2.22, '85Gus')
        mag_par('TC', 'CEMENTITE_D011', {{'FE'}, {'C'}}, 485, '10Hal')
        mag_par('BMAGN', 'CEMENTITE_D011', {{'FE'}, {'C'}}, 1.51, '16Goe')
        mag_par('TC', 'CEMENTITE_D011', {{'FE'}, {'VA'}}, 485, '16Goe')
        mag_par('BMAGN', 'CEMENTITE_D011', {{'FE'}, {'VA'}}, 1.51, '16Goe')
        };
    database = dm.database(elements, species, ghser_fe, phases, parameters);
end

function parameter = mag_par(kind, phase_name, constituents, value, ref)
    dm = calphad.data_model;
    parameter = dm.parameter_record(kind, phase_name, constituents, 0, ...
        dm.piece(298.15, 6000, [value, 0, 0, 0, 0, 0, 0, 0]), ref);
end

function parameter = Lpar(phase_name, constituents, degree, coefficients, ref)
    parameter = calphad.mixing.L_parameter( ...
        phase_name, constituents, degree, coefficients, ref, 298.15, 6000);
end
