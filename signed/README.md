# Signed triple counts and local ranks in GO(2,4)

Read GO24-signed-transport.md first. Sections 1 through 5 apply without a rank assumption. Sections 6 through 9 give necessary conditions when the binary opposition rank is 28. The four earlier rank notes and three_lines.md are included so the proof dependencies can be inspected. The rank-26 recognition result and the new restrictions still leave unrestricted uniqueness open.

Extract this archive at the root of the [pinned checkout](https://github.com/SCeevee-6/generalized-polygon-schemes/tree/727b4a41aa93462ef30a51db2ae6ffffb47cd3ac). Use Python 3.10 or later with NumPy and SciPy. From the checkout root run

~~~sh
sh signed/replay.sh
~~~

The replay runs all the checks in the order recorded in replay.log. It uses the checkout's thin directory and data/generators.npy. To run just the new checks from the checkout root use

~~~sh
python3 signed/check_signed.py
python3 signed/check_pencil.py
python3 signed/check_spaces.py
python3 signed/check_signed_model.py data/generators.npy
~~~

The first three require only the Python standard library. They check the sign and Fourier calculations, finite plane and matching cases, the integer bounds and the subspace example. The last reconstructs the point graph and tests all 187,200 ordered label triples over the 2,925 base lines, along with the evaluation ranks at all 8,775 flags of Ree–Tits. The model is a consistency check. The implications for arbitrary octagons use the mathematical arguments in the notes. There is no exhaustive enumeration of octagons in the package.
