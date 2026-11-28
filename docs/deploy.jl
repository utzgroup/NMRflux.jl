# This script deploys the currently built documentation
# to gh-pages branch of the repository.
# (c)2025 Marcel Utz

import Base.Filesystem

run(`echo deploying...`)
tmpPath = Filesystem.tempname()
print("File Path: $(tmpPath) \n")
run(`git clone ssh://git@github.com/utzgroup/NMRflux.jl --branch=gh-pages --single-branch $tmpPath`)
run(Cmd(`git status`,dir=tmpPath))
run(Cmd(`git rm -rf '*'`,dir=tmpPath))
run(Cmd(`cp -a ./build $(tmpPath)/docs`,dir="./"))
run(Cmd(`git add -A`,dir=tmpPath))
run(Cmd(`git status`,dir=tmpPath))
run(Cmd(`git commit -m "automated deployment"`,dir=tmpPath))
# run(Cmd(`git log`,dir=tmpPath))
run(Cmd(`git push`,dir=tmpPath))
