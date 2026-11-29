# ----------------------------------------------
# 3. Extract OHI Stressor / Cumulative Impact values for Atlantic Octocoral Traits
library(terra)


# fishing 2003-2013 trend
ohi_fishing<- rast("C:/Users/mayuc/Downloads/commercial_fishing_demersal_destructive_2003-2013_trend.tif")



# atlantic_traits（longitude, latitude）spatial geometry
# removed NA
atlantic_valid <- atlantic_traits %>%
  filter(!is.na(longitude), !is.na(latitude))

atlantic_pts <- vect(
  atlantic_valid, 
  geom = c("longitude", "latitude"), 
  crs = "EPSG:4326"
)

# ③ OHIラスターと同じ座標系（Mollweide図法）にポイントを変換
atlantic_pts_moll <- project(atlantic_pts, crs(ohi_raster))

# ④ 各地点の生の数値を抽出して、元のデータフレームに列として結合
extracted_ohi <- terra::extract(ohi_raster, atlantic_pts_moll) %>%
  select(-ID) # 自動付与される行番号ID列を削除

atlantic_traits_with_ohi <- bind_cols(atlantic_valid, extracted_ohi)

# ⑤ 数値が正しく入ったか確認
glimpse(atlantic_traits_with_ohi)
summary(extracted_ohi)

# 必要であればCSVとして保存（これでExcel等でも数値の表として見られます）
write_csv(atlantic_traits_with_ohi, "Data/atlantic_octocoral_traits_with_ohi.csv")
