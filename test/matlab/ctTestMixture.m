classdef ctTestMixture < ctTestCase

    properties
        mix
        phase1
        phase2
    end

    properties (SetAccess = protected)
        rtol = 1e-6;
        atol = 1e-8;
    end

    methods (TestMethodSetup)

        function createMixture(self)
            self.phase1 = ct.Solution('h2o2.yaml', '', 'none');
            self.phase2 = ct.Solution('air.yaml');
            self.mix = ct.Mixture({self.phase1, 1.0; self.phase2, 2.0});
        end

    end

    methods

        function k = globalSpeciesIndex(self, name, p)
            phases = {self.phase1, self.phase2};
            k = self.mix.speciesIndex(phases{p}.speciesIndex(name), p);
        end

    end

    methods (Test)

        function testNAtoms(self)
            kOH = self.globalSpeciesIndex('OH', 1);
            kN2 = self.globalSpeciesIndex('N2', 2);
            mH = self.mix.elementIndex('H');
            mO = self.mix.elementIndex('O');
            mN = self.mix.elementIndex('N');

            self.verifyEqual(self.mix.nAtoms(kOH, mH), 1);
            self.verifyEqual(self.mix.nAtoms(kOH, mO), 1);
            self.verifyEqual(self.mix.nAtoms(kOH, mN), 0);

            self.verifyEqual(self.mix.nAtoms(kN2, mN), 2);
            self.verifyEqual(self.mix.nAtoms(kN2, mH), 0);
        end

        function testPhaseMoles(self)
            M = self.mix.phaseMoles();
            self.verifyEqual(M, [1.0, 2.0]);
            self.verifyEqual(self.mix.phaseMoles(1), M(1));
            self.verifyEqual(self.mix.phaseMoles(2), M(2));

            self.mix.setPhaseMoles(2, 4);
            self.verifyEqual(self.mix.phaseMoles(2), 4.0);
        end

        function testSpeciesMoles(self)
            self.mix.setSpeciesMoles('H2:1.0, NO2:4.0');
            P = self.mix.phaseMoles();
            S = self.mix.speciesMoles();

            self.verifyEqual(P, [1.0, 4.0]);
            kH2 = self.globalSpeciesIndex('H2', 1);
            kNO2 = self.globalSpeciesIndex('NO2', 2);
            self.verifyEqual(S(kH2), 1.0);
            self.verifyEqual(S(kNO2), 4.0);
            self.verifyEqual(self.mix.speciesMoles(kH2), 1.0);
            self.verifyEqual(self.mix.speciesMoles(kNO2), 4.0);

            S(3) = 7;
            self.mix.setSpeciesMoles(S);
            self.verifyEqual(self.mix.speciesMoles(3), S(3), 'RelTol', self.rtol);
            self.verifyEqual(self.mix.phaseMoles(1), ...
                             sum(S(1:self.phase1.nSpecies)), 'RelTol', self.rtol);
        end

        function testElementMoles(self)
            self.mix.setSpeciesMoles('H2:1.0, OH:4.0');
            m = [self.mix.elementIndex('H'), self.mix.elementIndex('O'), ...
                 self.mix.elementIndex('N')];
            expected = [6.0, 4.0, 0.0];

            for i = 1:length(m)
                self.verifyEqual(self.mix.elementMoles(m(i)), expected(i), ...
                                 'AbsTol', self.atol);
            end

            E = self.mix.elementMoles();
            self.verifyEqual(E(m), expected, 'AbsTol', self.atol);
        end

        function testIndexOutOfRange(self)
            id = 'Cantera:indexOutOfRange';
            np = self.mix.nPhases;
            nsp = self.mix.nSpecies;
            nel = self.mix.nElements;

            self.verifyError(@() self.mix.phaseMoles(0), id);
            self.verifyError(@() self.mix.phaseMoles(np + 1), id);
            self.verifyError(@() self.mix.phaseMoles(1.5), id);
            self.verifyError(@() self.mix.setPhaseMoles(0, 1.0), id);
            self.verifyError(@() self.mix.speciesMoles(0), id);
            self.verifyError(@() self.mix.speciesMoles(nsp + 1), id);
            self.verifyError(@() self.mix.elementMoles(0), id);
            self.verifyError(@() self.mix.elementMoles(nel + 1), id);
            self.verifyError(@() self.mix.nAtoms(0, 1), id);
            self.verifyError(@() self.mix.nAtoms(1, nel + 1), id);
            self.verifyError(@() self.mix.speciesIndex(1, np + 1), id);
            self.verifyError(@() self.mix.speciesIndex(self.phase1.nSpecies + 1, 1), id);
            self.verifyError(@() self.mix.speciesIndex(self.phase2.nSpecies + 1, 2), id);

            self.verifyEqual(self.mix.speciesIndex(self.phase2.nSpecies, 2), nsp);
        end

    end

end
