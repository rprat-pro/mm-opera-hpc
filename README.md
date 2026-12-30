# mm-opera-hpc

This directory groups together the various test cases implemented as part of the OperaHPC project.

## Installation using Spack [recommended]

```bash
git clone --depth=2 --branch=v1.2.3 https://github.com/spack/spack.git
source spack/share/spack/setup-env.sh
spack repo update builtin --branch develop
```

The last command selects the `develop` branch of the Spack packages, because their releases do not provide mfem-mgis yet.

The test cases require the `@master` version of mfem-mgis:

```bash
spack install mfem-mgis@master
spack load mfem-mgis
```

Build and run the test cases:

```bash
git clone https://github.com/rprat-pro/mm-opera-hpc.git
cmake -S mm-opera-hpc -B build
cmake --build build -j 4
ctest --test-dir build
```

For more details on installing mfem-mgis, for example on a supercomputer without internet access, see its installation guide: https://thelfer.github.io/mfem-mgis/installation_guide/installation_guide.html

## Over-pressurized bubbles scenario 

Directory: `bubble`.

![Bubble Case](/img/bubble/bubbles.png)

### Physical Problem

The case studied is the elastic computation of the stress field induced by an internal pressure prescribed in spherical porosities (e.g., a fission gas bubble for fuel) distributed randomly in a periodic representative volume element (RVE). The boundary condition is a zero macroscopic displacement gradient, which corresponds to a macroscopic strain equal to zero. The periodic surface of the RVE is defined according to a Voronoi tessellation principle in order to avoid truncated porosities and ensure a high quality of the periodic solution near the boundary. In the general case, the zero periodic displacement boundary condition prevents the volume expansion, which results in a non-zero macroscopic hydrostatic stress. The latter can be derived from the periodic elastic stress field with the equation: 

$$
p_{hyd} = -\dfrac{1}{3} tr\left(\dfrac{1}{V}\int_V \overline{\overline{\sigma}} dV\right)
$$

 where $V$ is the volume of the RVE and $\overline{\overline{\sigma}}$ the Cauchy stress field. The corresponding internal stress field induced by an internal pressure equal to ($p_{in}-p_{hyd}$) in porosities and a stress-free periodic boundary condition can be derived from the elastic superposition principle given by the equation 

$$
\overline{\overline{σ}}\left(p_{in}-p_{hyd}, 0\right) = \overline{\overline{σ}}\left(p_{in},p_{hyd}\right)+ p_{hyd} \overline{\overline{I}}  
$$
 
where $\overline{\overline{I}}$ is the identity tensor.

### Link to transient fission gas release

Fission gas stored in high burnup structure (HBS) porosities in nuclear fuel can be released due to an overfragmentation mechanism under certain conditions: we can use the present model to investigate this phenomenon. The fracture assessment is based on a purely elastic calculation: from the stress tensor we calculate the principal stresses, and we identify all the physical points where the following relationship is satisfied:

$$
\sigma_I^{max}\mid_i (p_{in}) > \sigma_R
$$

where $$σ_I^{max}\mid_i (p_{in})$$ is the maximal value of the first principal stress near the bubble $$i$$ subjected to the pressure $$p_{in}$$ and $$σ_R$$ the rupture stress giving the critical pressure leading to crack initiation. For a bubble $$i$$, the maximal value of the first principal stress $$\sigma_I^{max}\mid_i$$ corresponds to the maximal value at a distance $$R+\delta$$ from the centre of the bubble, with R the radius of the bubble and $$δ$$ the distance needed to reach the first Gauss integration point around the bubble in the finite element mesh.

The fractional fission gas release for bubbles all having the same internal pressure $$p_{in}$$ can be calculated as follows

$$
FGR=\dfrac{∑_i\left[V_i \mid\left(σ_I^{max} \mid_i \left(p_{in}\right)\right)>σ_R \right]}{∑_{i=1}^n V_i}
$$

under the assumption that, just after crack initiation, its propagation occurs under an unstable condition, effectively enabling the release of all the gas contained in the bubble out of the HBS volume element.

More details in [bubble/README.md](./bubble/README.md)

## Polycrystal Case

This test case illustrates the simulation of a Representative Volume Element (RVE) of a polycrystal made of uranium dioxide (`UO₂`). The objective is to study the mechanical viscoplastic response of the material under a macroscopic uniaxial loading. The example given in the repository of this test case corresponds to a simplification with a polycrystal composed of 5 crystals in order to enable an easy comparison with a reference solution given by the Cast3M code. 

![Polycrystal Case](img/polycrystal/polycrystal.png)

More details in [polycrystal/README.md](./polycrystal/README.md)

## Cermet Case

This example illustrates the simulation of a UO₂ polycrystalline microstructure with metallic interfaces at the grain boundaries (CERMET). The objective is to study the mechanical viscoplastic response of the material, including the strain localization in the metallic interface, under a macroscopic uniaxial loading. The example given in the repository of this test case corresponds to a simplification with only 5 grains in order to enable an easy comparison with a reference solution given by the Cast3M code.

![Cermet Case](img/cermet/cermet.png)

More details in [cermet/README.md](./cermet/README.md)

## License

The test cases are distributed under the [LGPL-3.0](LICENSE) license.

Copyright (C) 2024-present CEA.

This license does not cover the scripts `cermet/mesh/5grains.py`, `mesh/mesh_opera.py`, `polycrystal/mesh/5crystals.py` and `polycrystal/mesh/1000crystals.py`, adapted from the examples of Mérope and subject to [its own license](https://github.com/MarcJos/Merope/blob/main/Licence.txt).
