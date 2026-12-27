# Third-party notices

HapSV uses an adapted subset of [cuteHap 1.0.4](https://github.com/Meltpinkg/cuteHap/tree/d40c946b60b1e3426cd554a9a9678b87c0047aab) from commit `d40c946b60b1e3426cd554a9a9678b87c0047aab`. Its MIT license and copyright notice are included in [the vendored directory](src/hapsv/calling/_cutehap/LICENSE) and in the wheel. Credit for the underlying candidate engine belongs to its authors.

The candidate path is derived from the modified B branch used by the HapSV research caller. That branch changed parts of signature handling, read counting and genotyping. This distribution includes the insertion/deletion path, package-relative imports, and local Python equivalents of the overlap and parsing helpers. The original standalone launcher, extension build, and unused resolvers are omitted. The original algorithm is available at the commit above for comparison. The merged VCF keeps chromosome-qualified source record IDs to preserve the relationship to initial calls.

The upstream notice below applies to the included cuteHap-derived code.

MIT License

Copyright (c) 2018 JiangTao

Permission is hereby granted, free of charge, to any person obtaining a copy
of this software and associated documentation files (the "Software"), to deal
in the Software without restriction, including without limitation the rights
to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
copies of the Software, and to permit persons to whom the Software is
furnished to do so, subject to the following conditions:

The above copyright notice and this permission notice shall be included in all
copies or substantial portions of the Software.

THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
SOFTWARE.
