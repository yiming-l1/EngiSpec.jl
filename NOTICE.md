# Attribution

EngiSpec.jl is based on the public EngiBench framework API and the user-supplied controller notebook. Upstream project: IDEALLab/EngiBench, https://github.com/IDEALLab/EngiBench, reference commit a0c235f275314077a81421ad6c106f471b02411e.

The upstream GPL version 3 license is included as LICENSE and applies to this port. Preserve upstream notices when redistributing derived work. The original checkout retains its own attribution and citation files. Associated upstream datasets have separate terms; none are bundled here.

For academic attribution, see the upstream [CITATION.cff](https://github.com/IDEALLab/EngiBench/blob/a0c235f275314077a81421ad6c106f471b02411e/CITATION.cff) and README. This work is an experimental port and is not presented as an official IDEALLab release.

The native benchmark implementations additionally port the Q4/Hex8 structural
and thermoelastic formulations, density/overhang filters, photonics geometry,
and converter topology from the reference checkout. Beams2D's upstream backend
credits Niels Aage and Villads Egede Johansen and TopOpt-MMA-Python
(https://github.com/arjendeetman/TopOpt-MMA-Python). The photonics backend credits
Mark Fuge and the fancompute inverse-design workshop
(https://github.com/fancompute/workshop-invdesign).

The independently written Julia FDFD implementation follows Ceviche's Ez,
waveguide-mode and PML conventions: https://github.com/fancompute/ceviche.
Ceviche's MIT notice is retained in third_party/ceviche-LICENSE.
