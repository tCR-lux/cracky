# Notes:
#   - variables prefixed by a capital "C" means they refer to the container context

# ---- configuration ---------------------------------------------------------------------------------------------------
ASTER_IMAGE ?= simvia/code_aster:17.4.0     # pin; use :stable only for quick tests
PREPOST_IMAGE ?= aster-prepost:latest
# Adapted for my i7-1260P 32GB RAM (12 physical cores and 16 logical CPUs):
#   - 4 performance cores with hyperthreading (8 threads), -> we need to force oversubscription to allow 8 domain / 8 MPI
#     with Docker leveraging hyperthreading
#   - 8 efficiency cores with one thread each.
NCPUS             ?= 1
TLIM_1            ?= 7200
TLIM_2            ?= 14400
TLIM_3            ?= 43200
MEM_TOTAL_MB      ?= 26000
TLIM_post         ?= 7200
MPI_NBCPU_post    ?= 2
MEM_TOTAL_MB_post ?= 12000

# Per stage: MPI ranks, CPU set, total Aster memory budget (MB, split across the ranks)
# Override on the command line, e.g.  make MPI_NBCPU_3=4 CPUSET_3=0,2,4,6
MPI_NBCPU_1 ?= 4
MPI_NBCPU_2 ?= 4
MPI_NBCPU_3 ?= 4
CPUSET_1 ?= 0,2,4,6
CPUSET_2 ?= 0,2,4,6
CPUSET_3 ?= 0,2,4,6
CPUSET_post ?= 0,2
MEM_TOTAL_MB_1 ?= $(MEM_TOTAL_MB)
MEM_TOTAL_MB_2 ?= $(MEM_TOTAL_MB)
MEM_TOTAL_MB_3 ?= $(MEM_TOTAL_MB)
#

# !!! DO NOT USE spaces in names !!!
BUILD  ?= /scratch/simulation/aster/cracky/build
# Transform the case of relative path above to absolute path
override BUILD := $(abspath $(BUILD))
TBUILD := $(BUILD)/thermo
CB     := /build
cpath   = $(patsubst $(BUILD)/%,$(CB)/%,$(1))

UID := $(shell id -u)
GID := $(shell id -g)

DOCKER_RUN_ON = docker run --cpuset-cpus $(1) --shm-size=2g --rm --user $(UID):$(GID) -e HOME=/tmp \
                -e PRTE_MCA_rmaps_default_mapping_policy=:oversubscribe \
                -e OMPI_MCA_rmaps_base_oversubscribe=1 \
                -v $(CURDIR):/work -v $(BUILD):$(CB) -w /work
ASTER_SH_ON = $(call DOCKER_RUN_ON,$(1)) $(ASTER_IMAGE) bash -c

ASTER_ENV  = . /opt/activate.sh 2>/dev/null;
CPUSET_DEFAULT := 0,2
ASTER_SH   = $(call ASTER_SH_ON,$(CPUSET_DEFAULT))
PREPOST_SH = $(call DOCKER_RUN_ON,$(CPUSET_DEFAULT)) -e PYTHONPATH=$(CB) $(PREPOST_IMAGE)

MESH    := $(BUILD)/sample.med
MATERIAL    := $(BUILD)/material.py

# isothermal (Rousselier) outputs
EXPORT  := $(BUILD)/traction.export
FORCE   := $(BUILD)/force.dat
NECK    := $(BUILD)/neck.dat
RESMED  := $(BUILD)/result.med
OUT     := $(BUILD)/curves.csv $(BUILD)/curves.png

# thermo-mechanical outputs
TEXPORT := $(TBUILD)/traction_thermo.export
TRESMED := $(TBUILD)/result_th.med
TNPZ    := $(TBUILD)/fields.npz
TGIF    := $(TBUILD)/heat_vs_strain.gif
TPNG    := $(TBUILD)/dT_vs_p.png

# Catch solve failure depite the "| tee" that masks it
SHELL := /bin/bash
.SHELLFLAGS := -o pipefail -c

.PHONY: all \
        prepost-image material mesh solve post post_curves post_anim post_profiles \
		solve-therm post-therm \
		check-docker interruption link watch watch-png \
		clean distclean
all: post

link: | $(BUILD)
	@if [ "$(BUILD)" != "$(CURDIR)/build" ]; then \
	  if [ -e build ] && [ ! -L build ]; then echo "./build is a real directory, not touching it"; \
	  else ln -sfn $(BUILD) build; fi; \
	fi

# ---- docker images ---------------------------------------------------------------------------------------------------
prepost-image: .prepost.stamp
.prepost.stamp: Dockerfile.prepost
	docker build --progress=plain -t $(PREPOST_IMAGE) -f $< . && touch $@

check-docker: prepost-image | $(BUILD)
	@docker image inspect $(ASTER_IMAGE) >/dev/null 2>&1 || docker pull $(ASTER_IMAGE)
	@$(ASTER_SH) '$(ASTER_ENV) run_aster --version'
	@$(PREPOST_SH) python -c "import medcoupling, gmsh, matplotlib; print('prepost OK')"

$(BUILD) $(TBUILD):
	mkdir -p $@

# ---- material (shared by both stages) --------------------------------------------------------------------------------
material: $(MATERIAL)
$(MATERIAL): material.py | $(BUILD)
	cp $< $@

# ---- mesh (shared by both variants) ----------------------------------------------------------------------------------
mesh: $(MESH)
$(MESH): mesh.py | $(BUILD) .prepost.stamp
	$(PREPOST_SH) bash -c 'cd $(CB) && python /work/mesh.py'

# ---- isothermal ------------------------------------------------------------------------------------------------------
GAUSS   := $(BUILD)/gauss.med
BASEDIR := $(BUILD)/base
CBASE   := $(call cpath,$(BASEDIR))

# $(1)=id  $(2)=file stem  $(3)=base line
# We split post and solve here also to avoid a change in Post params to invalidate solve stages
define EXPORT_RULE
EXPORT$(1)    := $(BUILD)/$(2).export
PARAMS$(1)    := $(BUILD)/params-$(1).txt
MEM_MB_$(1)   := $$(shell expr $$(MEM_TOTAL_MB_$(1)) / $$(MPI_NBCPU_$(1)))
$$(shell mkdir -p $(BUILD); echo "$$(MPI_NBCPU_$(1)) $$(NCPUS) $$(MEM_MB_$(1)) $$(TLIM_$(1))" | cmp -s - $$(PARAMS$(1)) 2>/dev/null || echo "$$(MPI_NBCPU_$(1)) $$(NCPUS) $$(MEM_MB_$(1)) $$(TLIM_$(1))" > $$(PARAMS$(1)))
$$(EXPORT$(1)): $(2).export.in $$(PARAMS$(1)) | $(BUILD)
	sed -e 's|@COMM@|/work/$(2).comm|' -e 's|@BUILD@|$(CB)|g' \
	    -e 's|@MPI_NBCPU_$(1)@|$$(MPI_NBCPU_$(1))|g' -e 's|@follow simulationNCPUS@|$$(NCPUS)|g' \
	    -e 's|@MEM_MB_$(1)@|$$(MEM_MB_$(1))|g' -e 's|@TLIM_$(1)@|$$(TLIM_$(1))|g' $$< > $$@
endef

$(eval $(call EXPORT_RULE,1,traction-stage1,R base $(CBASE) R 0))
$(eval $(call EXPORT_RULE,2,traction-stage2,R base $(CBASE) D 0))
$(eval $(call EXPORT_RULE,3,traction-stage3,R base $(CBASE) D 0))
$(eval $(call EXPORT_RULE,post,traction-stage-post,R base $(CBASE) D 0))

STAMP1 := $(BUILD)/traction-stage1.done
STAMP2 := $(BUILD)/traction-stage2.done
STAMP3 := $(BUILD)/traction-stage3.done

$(STAMP1): $(EXPORT1) traction-stage1.comm $(MESH) $(MATERIAL)
	rm -rf $(BASEDIR) $(BASEDIR)_stage1
	@touch $(BUILD)/.stage1.start
	 $(call ASTER_SH_ON,$(CPUSET_1)) '$(ASTER_ENV) run_aster $(call cpath,$(EXPORT1))' | tee $(BUILD)/live-stage1.log
	@test -d $(BASEDIR) || { echo "stage 1 produced no base"; exit 1; }
	cp -a $(BASEDIR) $(BASEDIR)_stage1
	@touch $@

$(STAMP2): $(EXPORT2) traction-stage2.comm $(STAMP1)
	rm -rf $(BASEDIR) $(BASEDIR)_stage2
	cp -a $(BASEDIR)_stage1 $(BASEDIR)
	@touch $(BUILD)/.stage2.start
	@test "$$(grep -h '^t_end_stage1' traction-stage1.comm traction-stage2.comm | sort -u | wc -l)" = 1 \
      || { echo "t_end_stage1 differs between stage1 and stage2 comm files"; exit 1; }
	 $(call ASTER_SH_ON,$(CPUSET_2)) '$(ASTER_ENV) run_aster $(call cpath,$(EXPORT2))' | tee $(BUILD)/live-stage2.log
	@[ -n "$$(find $(BASEDIR) -type f -newer $(BUILD)/.stage2.start -print -quit)" ] \
	  || { echo "stage 2 wrote no new base"; exit 1; }
	cp -a $(BASEDIR) $(BASEDIR)_stage2
	@touch $@

$(STAMP3): $(EXPORT3) traction-stage3.comm $(STAMP2)
	rm -rf $(BASEDIR) $(BASEDIR)_stage3 && cp -a $(BASEDIR)_stage2 $(BASEDIR)
	@touch $(BUILD)/.stage3.start
	@test "$$(grep -h '^t_end_stage2' traction-stage2.comm traction-stage3.comm | sort -u | wc -l)" = 1 \
      || { echo "t_end_stage2 differs between stage2 and stage3 comm files"; exit 1; }
	@# Here, we accept an interruption to proceed to post-pro
	-$(call ASTER_SH_ON,$(CPUSET_3)) '$(ASTER_ENV) run_aster $(call cpath,$(EXPORT3))' | tee $(BUILD)/live-stage3.log
	@#
	@[ -n "$$(find $(BASEDIR) -type f -newer $(BUILD)/.stage3.start -print -quit)" ] \
	  || { echo "stage 3 wrote no new base (crash?)"; exit 1; }
	cp -a $(BASEDIR) $(BASEDIR)_stage3
	@touch $@

solve: $(FORCE)
$(FORCE) $(NECK) $(RESMED) &: $(EXPORTpost) traction-stage-post.comm $(STAMP3)
	rm -f $(FORCE) $(NECK) $(RESMED) $(GAUSS)
	rm -rf $(BASEDIR) && cp -a $(BASEDIR)_stage3 $(BASEDIR)
	$(call ASTER_SH_ON,$(CPUSET_post)) '$(ASTER_ENV) run_aster $(call cpath,$(EXPORTpost))' | tee $(BUILD)/post-run.log
	@test -f $(RESMED) || { echo "result.med missing: post run failed"; exit 1; }

post: $(BUILD)/post.stamp

$(BUILD)/post.stamp: post.py post_curves.py post_profiles.py post_anim.py \
                     $(FORCE) $(NECK) $(RESMED) | $(BUILD) .prepost.stamp
	$(PREPOST_SH) python post.py $(call cpath,$(FORCE)) $(call cpath,$(NECK)) $(call cpath,$(RESMED)) $(CB)
	touch $@

post_curves: $(BUILD)/curves.csv $(BUILD)/curves.png
$(BUILD)/curves.csv $(BUILD)/curves.png &: post_curves.py $(FORCE) $(NECK) | $(BUILD) .prepost.stamp
	$(PREPOST_SH) python post_curves.py $(call cpath,$(FORCE)) $(call cpath,$(NECK)) $(CB)

post_profiles: $(BUILD)/profiles.png
$(BUILD)/profiles.png: post_profiles.py $(RESMED) | $(BUILD) .prepost.stamp
	$(PREPOST_SH) python post_profiles.py $(call cpath,$(RESMED)) $(CB)

ANIM_FILES := $(BUILD)/anim.mp4 $(BUILD)/anim.gif $(BUILD)/last_frame.png
post_anim: $(BUILD)/anim.mp4
$(ANIM_FILES) &: post_anim.py $(RESMED) | $(BUILD) .prepost.stamp
	$(PREPOST_SH) python post_anim.py $(call cpath,$(RESMED)) $(CB)

# ---- thermo-mechanical -----------------------------------------------------------------------------------------------
$(TEXPORT): traction_thermo.export.in | $(TBUILD)
	sed -e 's|@COMM@|/work/traction_thermo.comm|' \
	    -e 's|@MESH@|$(call cpath,$(MESH))|' -e 's|@BUILD@|$(call cpath,$(TBUILD))|g' \
	    -e 's|@NCPUS@|$(NCPUS)|' -e 's|@MEM@|$(MEM_TOTAL_MB)|' -e 's|@TLIM@|$(TLIM_3)|' $< > $@

solve-therm: $(TRESMED)
$(TRESMED): $(TEXPORT) traction_thermo.comm $(MESH)
	$(ASTER_SH) 'run_aster $(call cpath,$(TEXPORT))'

# step 1 in the Code_Aster image (medcoupling), step 2 in the prepost image (matplotlib)
$(TNPZ): extract_med.py $(TRESMED)
	$(ASTER_SH) 'python3 /work/extract_med.py $(call cpath,$(TRESMED)) $(call cpath,$@)'

post-therm: $(TGIF)
$(TGIF) $(TPNG) &: post_anim.py $(TNPZ) .prepost.stamp
	$(PREPOST_SH) python post_anim.py $(call cpath,$(TNPZ)) $(call cpath,$(TBUILD))

# ---- Sonification ----------------------------------------------------------------------------------------------------
TWAV := $(TBUILD)/crack.wav
sound-therm: $(TWAV)
$(TWAV): post_sound.py $(TNPZ) .prepost.stamp
	$(PREPOST_SH) python post_sound.py $(TNPZ) $(TBUILD) --pcrit 0.1 --dur 8

# ---- follow simulation -----------------------------------------------------------------------------------------------
# Match the green line to RESI_GLOB_RELA in the .comm (make watch TOL=1e-5)
TOL ?= 1e-4

# viewer on the E-cores, so it doesn't compete with the solver on CPUs 0,2,4,6
WATCH_RUN = docker run --rm --user $(UID):$(GID) --cpuset-cpus 8-15 -e HOME=/tmp \
            -v $(CURDIR):/work -v $(BUILD):$(CB) -w /work

# Option A: live window through X11
watch: .prepost.stamp | $(BUILD)
	-xhost +SI:localuser:$(shell id -un)
	$(WATCH_RUN) -e DISPLAY=$(DISPLAY) -e MPLBACKEND=TkAgg -v /tmp/.X11-unix:/tmp/.X11-unix \
	  $(PREPOST_IMAGE) python watch_log.py --tol $(TOL) '$(CB)/live-stage*.log'

# Option B: refreshed PNGs, no display access needed from the container
# writes status-live-stage1.png, status-live-stage2.png, status-live-stage3.png
watch-png: .prepost.stamp | $(BUILD)
	$(WATCH_RUN) $(PREPOST_IMAGE) bash -c \
	  'while true; do \
	    python watch_log.py --once $(CB)/status.png --tol $(TOL) "$(CB)"/live-stage*.log; \
	    sleep 10; \
	  done'

interruption:
	pkill -USR1 -f "mpi4py traction-stage[0-9]"

# ---- cleanup ---------------------------------------------------------------------------------------------------------

clean:
	rm -rf $(BASEDIR) \
		$(STAMP1) $(STAMP2) $(STAMP3) \
		$(EXPORT1) $(EXPORT2) $(EXPORT3) $(EXPORTpost) \
		$(BASEDIR)_stage1 $(BASEDIR)_stage2 $(BASEDIR)_stage3 \
		$(GAUSS) \
		$(BUILD)/.stage1.start $(BUILD)/.stage2.start $(BUILD)/.stage3.start \
		$(BUILD)/post-run.log \
		$(BUILD)/params-*.txt \
		$(FORCE) $(NECK) $(RESMED) $(OUT)
	rm -rf $(TBUILD)

distclean:
	@test -n "$(BUILD)" -a "$(BUILD)" != "/" 
	rm -rf $(BUILD) .prepost.stamp
	@if [ -L build ]; then rm -f build; fi
