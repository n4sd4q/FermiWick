#!/usr/bin/env python3
"""The demo video, Media/demo.mp4, its looping preview and its poster: the session of README.md as a notebook that writes itself.
How it is made is common to the packages: family_video.py, a copy of the one of the hub. The scenes are listed here: the title,
how long the scene stays when it is complete (seconds), and its code blocks (0 the opening, 1, 2... those of "A first example").

    python3 Development/make_demo_video.py            (--poster: only the poster; --frames: the scenes, in build/video)
"""
import os

import family_video

SCENES = [("Wick’s theorem", 2.6, 0),
          ("Normal order, with the spins recognized", 1.8, 2, 3),
          ("Superexchange", 2.4, 4),
          ("A flux through a triangle", 2.4, 5),
          ("The Hubbard dimer", 2.2, 1, 6, 7),
          ("Mean field", 2.4, 9),
          ("From free electrons to the Mott insulator", 3.4, 10)]

if __name__ == "__main__":
    family_video.make(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "FermiWick", scenes=SCENES, first=-1, axis="75%",
                      kernels=["FermiWick/Kernel/%s.wl" % f for f in ("FermiWick", "Fock", "Gutzwiller")],
                      style="#scene7 .result { zoom: 0.72; }")
