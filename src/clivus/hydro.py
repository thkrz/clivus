GAMMA_W = 9.81


class Static:
    def __init__(self, phreatic):
        self.phreatic = phreatic

    def __call__(self, x, z):
        return GAMMA_W * max(0.0, self.phreatic(x) - z)


class Zero:
    def __call__(self, x, z):
        return 0.0
