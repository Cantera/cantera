classdef ctTestOneD < ctTestCase

    methods (Test)

        function testDomainTypes(self)
            gas = ct.Solution('h2o2.yaml');

            self.verifyEqual(ct.oneD.FreeFlow(gas).domainType, 'free-flow');
            self.verifyEqual(ct.oneD.AxisymmetricFlow(gas).domainType, ...
                             'axisymmetric-flow');
            self.verifyEqual(ct.oneD.UnstrainedFlow(gas).domainType, ...
                             'unstrained-flow');

            self.verifyEqual(ct.oneD.Inlet(gas).domainType, 'inlet');
            self.verifyEqual(ct.oneD.Outlet(gas).domainType, 'outlet');
            self.verifyEqual(ct.oneD.OutletRes(gas).domainType, 'outlet-reservoir');
            self.verifyEqual(ct.oneD.SymmetryPlane(gas).domainType, 'symmetry-plane');
            self.verifyEqual(ct.oneD.Surface(gas).domainType, 'surface');
        end

        function testReactingSurfaceDomainType(self)
            gas = ct.Solution('diamond.yaml', 'gas');
            solid = ct.Solution('diamond.yaml', 'diamond');
            surf = ct.Interface('diamond.yaml', 'diamond_100', gas, solid);

            self.verifyEqual(ct.oneD.ReactingSurface(surf).domainType, ...
                             'reacting-surface');
        end

    end

end
