"""Read giant 1D HDF5 shuffle+deflate chunks once, using private ephemeral disk stripe buffers."""

import numpy as np, tempfile, zlib


class StreamDataset:
    def __init__(self, d):
        assert d.ndim == 1
        self.d = d
        self.cs = d.chunks[0]
        self.n = d.dtype.itemsize
        assert list(d._filters) == ["shuffle", "gzip"]
        self.files = []
        for k in range(d.id.get_num_chunks()):
            m = d.id.get_chunk_info(k)
            assert m.filter_mask == 0 and m.chunk_offset == (k * self.cs,)
            f = tempfile.TemporaryFile(dir=".cache")
            de = zlib.decompressobj()
            with open(d.file.filename, "rb") as raw:
                raw.seek(m.byte_offset)
                left = m.size
                while left:
                    b = raw.read(min(left, 131072))
                    assert b
                    left -= len(b)
                    f.write(de.decompress(b))
            f.write(de.flush())
            assert f.tell() == self.cs * self.n and de.eof
            self.files.append(f)

    def __getitem__(self, q):
        s, e = q.start, q.stop
        a = np.empty((self.n, e - s), dtype="u1")
        cur = s
        while cur < e:
            k, i = divmod(cur, self.cs)
            n = min(e - cur, self.cs - i)
            for j in range(self.n):
                f = self.files[k]
                f.seek(self.cs * j + i)
                a[j, cur - s : cur - s + n] = np.frombuffer(f.read(n), dtype="u1")
            cur += n
        return a.T.copy().view(self.d.dtype).ravel()
