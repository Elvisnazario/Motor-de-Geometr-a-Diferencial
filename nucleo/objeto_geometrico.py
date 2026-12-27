"""Clase base de los objetos geométricos del núcleo."""


class ObjetoGeometrico:
    def __init__(self, nombre, variedad, indices):
        self.nombre = nombre
        self.variedad = variedad
        self.indices = list(indices)
