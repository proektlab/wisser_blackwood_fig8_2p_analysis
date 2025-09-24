from setuptools import setup, find_packages

install_requires = [
    "asyncssh",
    "caiman>=1.10.0",
    "dask",
    "hdf5storage",
    "mesmerize-core",
    "mslex",
    "nest-asyncio",
]


setup(
    name="cmcode",
    description="Caiman 2P analysis code for Wisser, Blackwood et al., 2025",
    version="0.1.0",
    install_requires=install_requires,
    packages=find_packages(),
    author="Ethan Blackwood",
    author_email="ethanbb@pennmedicine.upenn.edu"
)