# Third-party notices

This package is released under the GNU General Public License v3.0 (see `LICENSE`).
It contains code from one other project, used under that project's licence.

## Iterative null-space projection

`python/simulation/inlp.py` contains two functions, `get_rowspace_projection` and
`get_projection_to_intersection_of_nullspaces`, taken from

> Shauli Ravfogel, Yanai Elazar, Hila Gonen, Michael Twiton and Yoav Goldberg (2020).
> Null It Out: Guarding Protected Attributes by Iterative Nullspace Projection.
> Proceedings of the 58th Annual Meeting of the Association for Computational Linguistics.
> Code: https://github.com/shauli-ravfogel/nullspace_projection (`src/inlp-oop/inlp.py`)

That code is distributed under the following licence:

```
MIT License

Copyright (c) 2022 Shauli Ravfogel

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

```

## Software and models used but not included

- The simulation texts are generated with the GPT-2 language model (124M parameters)
  of Radford et al. (2019), downloaded at run time through the `transformers` library.
- The topic-finder matrices of the application were produced with MALLET
  (McCallum 2002), which is not part of this package.
