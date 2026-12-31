import itertools

import sympy as sp

from conexion import Conexion
from geometria.integrador_geodesicas import IntegradorGeodesicas
from metrica import Metrica
from nucleo.tensor import Tensor as TensorNucleo
from nucleo.variedad import Variedad as VariedadNucleo
from ricci import Ricci
from riemann import Riemann
from tensor import Tensor as TensorRaiz
from variedad import Variedad as VariedadRaiz


def test_imports_del_nucleo_conservan_identidad():
    assert TensorRaiz is TensorNucleo
    assert VariedadRaiz is VariedadNucleo
    assert callable(IntegradorGeodesicas)


def test_minkowski_cartesiano_tiene_riemann_y_ricci_nulos():
    from variedad import Variedad

    coordenadas = sp.symbols("t x y z")
    firma = (1, -1, -1, -1)
    psi = (0, 0, 0, 0)
    eta = sp.diag(1, -1, -1, -1)

    assert len(coordenadas) == 4
    assert len(firma) == 4
    assert len(psi) == 4

    variedad = Variedad(coordenadas=coordenadas, firma=firma)
    metrica = Metrica(variedad, A=1, B=0, psi=psi, eta=eta)
    assert metrica.g_cov == eta

    conexion = Conexion(variedad, metrica)
    riemann = Riemann(variedad, conexion)
    ricci = Ricci(riemann)

    componentes_riemann_antes = tuple(riemann.R)
    componentes_ricci_antes = dict(ricci.componentes)

    assert riemann.es_plano()
    assert tuple(riemann.R) == componentes_riemann_antes
    assert ricci.es_nulo()
    assert dict(ricci.componentes) == componentes_ricci_antes

    assert ricci[(0, 0)] == 0
    componentes_ricci_antes = dict(ricci.componentes)
    assert ricci.es_nulo()
    assert dict(ricci.componentes) == componentes_ricci_antes

    for indices in itertools.product(range(4), repeat=4):
        assert sp.simplify(riemann[indices]) == sp.S.Zero, (
            f"Riemann{indices} no es nulo"
        )

    for indices in itertools.product(range(4), repeat=2):
        assert sp.simplify(ricci[indices]) == sp.S.Zero, (
            f"Ricci{indices} no es nulo"
        )
