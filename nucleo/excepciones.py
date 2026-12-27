"""Excepciones del núcleo del Motor de Geometría Diferencial."""


class ErrorDimension(ValueError):
    """Error de dimensión o de índices fuera de rango."""


class ErrorIndicesIncompatibles(ValueError):
    """Error al operar con estructuras de índices incompatibles."""


class ErrorObjetoNoRegistrado(LookupError):
    """Error al consultar o registrar un objeto geométrico."""


class ErrorContraccion(ValueError):
    """Error al intentar una contracción tensorial inválida."""
