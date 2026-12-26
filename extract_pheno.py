"""Minimal reader for the published R workspace."""
import gzip
import struct
from pathlib import Path

import numpy as np
import pandas as pd


class XdrReader:
    def __init__(self, data):
        self.data = data
        self.offset = 0
        self.references = []

    def read(self, size):
        result = self.data[self.offset:self.offset + size]
        self.offset += size
        return result

    def integer(self):
        return struct.unpack('>i', self.read(4))[0]

    def value(self):
        flags = self.integer()
        kind = flags & 255
        if kind == 255:
            reference = flags >> 8 or self.integer()
            return self.references[reference - 1]
        if kind in {0, 254}:
            return None
        if kind == 1:
            symbol = self.value()
            self.references.append(symbol)
            return symbol
        if kind == 2:
            attributes = self.value() if flags & 512 else None
            assert attributes is None
            name = self.value() if flags & 1024 else None
            return (name, self.value(), self.value())
        if kind == 9:
            size = self.integer()
            return None if size == -1 else self.read(size).decode('utf-8', errors='replace')
        if kind in {10, 13, 14, 16, 19}:
            size = self.integer()
            if kind in {16, 19}:
                values = [self.value() for _ in range(size)]
            else:
                width, dtype = (8, '>f8') if kind == 14 else (4, '>i4')
                values = np.frombuffer(self.read(size * width), dtype=dtype)
            return (values, self.value()) if flags & 512 else values
        raise ValueError(f'Unexpected R serialization type {kind}, flags={flags}, offset={self.offset}')


