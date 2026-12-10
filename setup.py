from setuptools import setup, find_packages


setup(
    name="more_dynamics",
    version="0.1.0",
    packages=find_packages(include=["more_dynamics", "more_dynamics.*"]),
    include_package_data=True,
    install_requires=[
        "casadi>=3.5.5",
        "more_common>=0.1.0",
        "rpp-common>=0.1.0",
        "rpp-py>=0.1.0",
        "numpy",
        "more_transformations>=1.1.3,<2",
    ],
)
