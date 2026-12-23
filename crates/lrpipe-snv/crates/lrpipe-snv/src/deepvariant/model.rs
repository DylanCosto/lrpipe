//! The files of DeepVariant's networks, as its release has them.

use std::fs;
use std::path::{Path, PathBuf};

use anyhow::{Context, Result, bail};
use serde_json::Value;
use snv_infer::IMAGE_MODEL_FILES;

/// The file of a model directory that says how the model wants to be used.
const SETTINGS: &str = "model.example_info.json";

/// What [`SETTINGS`] says of the model this caller is written for, but for a path in DeepVariant's
/// image.
const EXPECTED: &str = include_str!("model_settings.json");

/// DeepVariant 1.10.0's networks for PacBio HiFi reads, which `--caller deepvariant` calls with.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct DeepVariantModel {
    dir: PathBuf,
    small: PathBuf,
}

impl DeepVariantModel {
    /// The main network in the directory `dir` (DeepVariant's `models/pacbio`), and the `small`
    /// one that settles the clear candidates before it. Without one given, that is
    /// `../../smallmodels/NAME/model.keras` from the directory NAME, where DeepVariant's image has
    /// it; `option` is how it can be given.
    ///
    /// # Errors
    ///
    /// If the main network is another than the one this caller is written for, which would need
    /// other images or candidates chosen in another way, or a file is missing.
    pub fn find(dir: &Path, small: Option<&Path>, option: &str) -> Result<Self> {
        check_settings(dir)?;
        let small = match small {
            Some(small) => small.to_owned(),
            None => beside(dir)?.with_context(|| {
                format!(
                    "the small model that goes with {} is not where DeepVariant's image has it \
                     (../../smallmodels/NAME/model.keras): give its path as {option}",
                    dir.display()
                )
            })?,
        };
        let model = Self { dir: dir.to_owned(), small };
        for file in model.files() {
            if !file.is_file() {
                bail!("{} of DeepVariant's model is missing", file.display());
            }
        }
        Ok(model)
    }

    /// The main network's directory.
    #[must_use]
    pub fn dir(&self) -> &Path {
        &self.dir
    }

    /// The small model's Keras file.
    #[must_use]
    pub fn small(&self) -> &Path {
        &self.small
    }

    /// The files a run reads: the small model first, then the main network's.
    #[must_use]
    pub fn files(&self) -> Vec<PathBuf> {
        let main = IMAGE_MODEL_FILES.into_iter().chain([SETTINGS]);
        std::iter::once(self.small.clone()).chain(main.map(|name| self.dir.join(name))).collect()
    }
}

/// The small model where DeepVariant's image has it, if it is there.
fn beside(dir: &Path) -> Result<Option<PathBuf>> {
    let dir = fs::canonicalize(dir).with_context(|| format!("resolving {}", dir.display()))?;
    let image = dir.file_name().zip(dir.parent().and_then(Path::parent));
    let small = image.map(|(name, image)| image.join("smallmodels").join(name).join("model.keras"));
    Ok(small.filter(|path| path.is_file()))
}

/// Fails unless the model in `dir` is the one this caller is written for.
fn check_settings(dir: &Path) -> Result<()> {
    let path = dir.join(SETTINGS);
    let text = fs::read_to_string(&path)
        .with_context(|| format!("{} is not a model directory of DeepVariant's: no {SETTINGS}", dir.display()))?;
    let mut found: Value = serde_json::from_str(&text).with_context(|| format!("reading {}", path.display()))?;
    if let Some(flags) = found.get_mut("flags_for_calling").and_then(Value::as_object_mut) {
        // A path inside DeepVariant's image.
        flags.remove("trained_small_model_path");
    }
    let expected: Value = serde_json::from_str(EXPECTED).context("reading the settings this caller is written for")?;
    if found != expected {
        bail!(
            "{} does not have the settings of DeepVariant 1.10.0's model for PacBio HiFi reads, the only one that can \
             be called with",
            path.display()
        );
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use serde_json::json;

    use super::*;

    fn settings() -> Value {
        serde_json::from_str(EXPECTED).expect("JSON")
    }

    /// A model directory laid out as in DeepVariant's image, without weights in it.
    struct Image(PathBuf);

    impl Image {
        fn new(name: &str) -> Self {
            let image = Self(std::env::temp_dir().join(format!("lrpipe-snv-model-{name}-{}", std::process::id())));
            let _ = fs::remove_dir_all(&image.0);
            fs::create_dir_all(image.dir().join("variables")).expect("created");
            fs::create_dir_all(image.0.join("smallmodels/pacbio")).expect("created");
            for file in IMAGE_MODEL_FILES {
                fs::write(image.dir().join(file), "").expect("written");
            }
            let mut settings = settings();
            settings["flags_for_calling"]["trained_small_model_path"] = json!("/opt/smallmodels/pacbio/model.keras");
            image.write(&settings);
            image
        }

        fn dir(&self) -> PathBuf {
            self.0.join("models/pacbio")
        }

        fn write(&self, settings: &Value) {
            fs::write(self.dir().join(SETTINGS), settings.to_string()).expect("written");
        }

        fn find(&self, small: Option<&Path>) -> Result<DeepVariantModel> {
            DeepVariantModel::find(&self.dir(), small, "--small")
        }
    }

    impl Drop for Image {
        fn drop(&mut self) {
            let _ = fs::remove_dir_all(&self.0);
        }
    }

    #[test]
    fn a_model_with_other_settings_is_refused() {
        let image = Image::new("settings");
        check_settings(&image.dir()).expect("DeepVariant's own, with a path in its image");
        let mut other = settings();
        other["flags_for_calling"]["pileup_image_height"] = json!(200);
        image.write(&other);
        let error = image.find(None).expect_err("another image").to_string();
        assert!(error.contains("does not have the settings of DeepVariant 1.10.0's model"), "{error}");
        fs::remove_file(image.dir().join(SETTINGS)).expect("removed");
        let error = image.find(None).expect_err("no settings").to_string();
        assert!(error.ends_with("is not a model directory of DeepVariant's: no model.example_info.json"), "{error}");
    }

    #[test]
    fn the_small_model_is_found_where_the_image_has_it() {
        let image = Image::new("small");
        let error = image.find(None).expect_err("none there").to_string();
        assert!(error.ends_with("(../../smallmodels/NAME/model.keras): give its path as --small"), "{error}");
        let small = image.0.join("smallmodels/pacbio/model.keras");
        fs::write(&small, "").expect("written");
        let found = image.find(None).expect("beside the model");
        assert_eq!(found.small(), fs::canonicalize(&small).expect("there"));

        let elsewhere = image.0.join("elsewhere.keras");
        assert!(image.find(Some(&elsewhere)).expect_err("not there").to_string().contains("elsewhere.keras"));
        fs::write(&elsewhere, "").expect("written");
        let given = image.find(Some(&elsewhere)).expect("given");
        assert_eq!((given.dir(), given.small()), (&*image.dir(), &*elsewhere));
        assert_eq!(given.files().len(), 4);
        assert!(given.files().iter().all(|file| file.is_file()), "{:?}", given.files());
    }

    #[test]
    fn a_model_without_its_weights_is_refused() {
        let image = Image::new("weights");
        fs::write(image.0.join("smallmodels/pacbio/model.keras"), "").expect("written");
        fs::remove_file(image.dir().join(IMAGE_MODEL_FILES[1])).expect("removed");
        let error = image.find(None).expect_err("no weights").to_string();
        assert!(error.contains("variables.data-00000-of-00001 of DeepVariant's model is missing"), "{error}");
    }
}
