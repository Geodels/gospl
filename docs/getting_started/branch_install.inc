.. Shown only in the documentation of a branch without packages (dev, a feature
   branch): conf.py sets the `branchdocs` tag. Included by every Getting started
   page; keep it valid for the branch (AGENTS.md > "Docs of a branch without
   packages").

.. only:: branchdocs

    .. important::

        **Installing the version this documentation describes.** This
        documentation is for |docversion|. No conda, PyPI or Docker package holds
        it: they hold the latest release, without the processes and options added
        since. Install goSPL from its branch, in the conda environment of that
        branch (its ``environment.yml`` lists the dependencies the branch needs):

        .. parsed-literal::

            curl |gospl_env| --output environment.yml
            mamba env create -f environment.yml       # creates the environment "gospl"
            mamba activate gospl
            pip install --no-deps --no-build-isolation git+https://github.com/Geodels/gospl.git@\ |examples_ref|

        or from a clone (to update it later with ``git pull`` and the same
        ``pip install``):

        .. parsed-literal::

            git clone -b |examples_ref| https://github.com/Geodels/gospl.git
            cd gospl
            pip install --no-deps --no-build-isolation .

        Check it with ``python -c "import gospl; print(gospl.__version__, gospl.__file__)"``.
        On NCI Gadi, follow :ref:`installHPC.branch` with this branch. In the
        examples' Docker image, run the ``pip install ... git+...`` line above in
        a JupyterLab terminal.
