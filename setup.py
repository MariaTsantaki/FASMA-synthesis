from setuptools import setup
 
setup(
    name='FASMA',
    version='2.0',
    description='FASMA-synthesis',
    url='http://github.com/MariaTsantaki/FASMA-synthesis',
    author='Maria Tsantaki',
    license='MIT',
    packages=['FASMA'],
    scripts=['bin/fasma'],
    include_package_data=True,
    python_requires='>=3.9',
    install_requires=[
        'numpy>=1.24',
        'scipy>=1.10',
        'pandas>=1.5',
        'matplotlib>=3.6',
        'astropy>=5.2',
        'PyAstronomy>=0.20',
        'PyYAML>=6.0',
        'periodictable>=1.6',
    ],
    extras_require={'test': ['pytest', 'coverage']},
    zip_safe=False,
)
 
